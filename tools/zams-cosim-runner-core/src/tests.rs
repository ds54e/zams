use super::*;

// A small stateful backend for the reference Sar11 transcripts. The trial
// bit is hidden state, so restoring the last output alone cannot pass.
#[derive(Default)]
struct Sar {
    ports: Vec<Port>,
    trial: u64,
    code: u64,
    done: bool,
}

impl Sar {
    fn load(_: &Design) -> Result<Self> {
        Ok(Self {
            ports: vec![
                Port::input("clk", 1),
                Port::input("rst", 1),
                Port::input("start", 1),
                Port::input("cmp", 1),
                Port::output("dac", 11),
                Port::output("code", 11),
                Port::output("busy", 1),
                Port::output("done", 1),
            ],
            ..Self::default()
        })
    }
}

impl DigitalBackend for Sar {
    fn design_id(&self) -> &str {
        "sar11-v1"
    }
    fn ports(&self) -> &[Port] {
        &self.ports
    }
    fn settle(&mut self, _: &[u64]) -> Result<()> {
        Ok(())
    }

    fn commit(&mut self, e: &Edges<'_>) -> Result<()> {
        if e.rising(0) {
            if e.current[1] != 0 {
                self.trial = 0;
                self.code = 0;
                self.done = false;
            } else if self.trial != 0 {
                if e.current[3] != 0 {
                    self.code |= self.trial;
                }
                self.trial >>= 1;
                self.done = self.trial == 0;
            } else if self.done {
                self.done = false;
            } else if e.current[2] != 0 {
                self.code = 0;
                self.trial = 1024;
            }
        }
        Ok(())
    }

    fn output(&self, id: usize) -> Result<Logic> {
        Ok(Logic::Value(match id {
            4 => self.code | self.trial,
            5 => self.code,
            6 => u64::from(self.trial != 0),
            7 => u64::from(self.done),
            _ => panic!("unexpected read of input {id}"),
        }))
    }
}

const EVENT: &str = "-s Sar11 --event --stop 17 --a2d start:1 --a2d clk:1 --a2d cmp:1 --a2d rst:1 --d2a dac:11 --d2a busy:1 --adc done code sar.veryl";
const PIPE: &str = "--top Sar11 --stdio sar.veryl";

fn sar(args: &str, input: &str) -> Result<String> {
    let mut out = Vec::new();
    run(
        args.split_whitespace(),
        input.as_bytes(),
        &mut out,
        Sar::load,
    )?;
    Ok(String::from_utf8(out)?)
}

#[test]
fn protocol_probe_skips_loader_and_emit_ports_preserves_declaration_order() {
    let mut out = Vec::new();
    run(["--protocol"], &b""[..], &mut out, |_| -> Result<Sar> {
        panic!("probe loaded design")
    })
    .unwrap();
    assert_eq!(out, b"ZAMS_COSIM_RUNNER_V4\n");
    for (args, lang) in [
        ("--lang sv --top Sar11", Language::Sv),
        ("--lang veryl -s Sar11", Language::Veryl),
        ("-s Sar11", Language::Veryl),
    ] {
        let mut out = Vec::new();
        run(
            format!("{args} --emit-ports sar.veryl").split_whitespace(),
            &b""[..],
            &mut out,
            |design| {
                assert_eq!(design.lang, lang);
                assert_eq!(design.top, "Sar11");
                assert_eq!(design.sources, [std::path::Path::new("sar.veryl")]);
                Sar::load(design)
            },
        )
        .unwrap();
        assert_eq!(out, b"module Sar11(input [0:0] clk, input [0:0] rst, input [0:0] start, input [0:0] cmp, output [10:0] dac, output [10:0] code, output [0:0] busy, output [0:0] done); endmodule\n");
    }
}

#[test]
fn ordered_sv_preprocessor_options_are_validated_before_loading() {
    let args = "-s Sar11 -I one -Itwo --include-dir three --define N=4 -DTEST -D X=a=b dut.sv";
    run(args.split_whitespace(), &b""[..], Vec::new(), |design| {
        assert_eq!(
            design.include_dirs,
            ["one", "two", "three"].map(std::path::Path::new)
        );
        assert_eq!(design.defines, ["N=4", "TEST", "X=a=b"]);
        Sar::load(design)
    })
    .unwrap();
    for bad in [
        "-D",
        "--include-dir",
        "-D=1",
        "--define 2X",
        "-I inc sar.veryl",
        "--lang veryl -DFLAG",
    ] {
        assert!(sar(&format!("-s Sar11 {bad}"), "").is_err(), "{bad}");
    }
}

#[test]
fn mixed_language_cli_contract() {
    use std::path::Path;

    for lang in ["--lang mixed", ""] {
        let args =
            format!("{lang} -s Sar11 --sv-source a.sv sar.veryl --sv-source b.sv core.veryl");
        run(args.split_whitespace(), &b""[..], Vec::new(), |design| {
            assert_eq!(design.lang, Language::Mixed);
            assert_eq!(design.top, "Sar11");
            assert_eq!(design.sources, ["sar.veryl", "core.veryl"].map(Path::new));
            assert_eq!(design.sv_sources, ["a.sv", "b.sv"].map(Path::new));
            Sar::load(design)
        })
        .unwrap();
    }
    let missing = "--lang mixed requires a Veryl source and at least one --sv-source";
    for (args, expected) in [
        ("--lang mixed sar.veryl", missing),
        ("--sv-source a.sv", missing),
        (
            "--lang sv --sv-source a.sv sar.veryl",
            "--sv-source requires --lang mixed",
        ),
        (
            "--lang veryl --sv-source a.sv sar.veryl",
            "--sv-source requires --lang mixed",
        ),
        ("--lang vhdl", "expected --lang sv|veryl|mixed"),
    ] {
        assert_eq!(
            sar(&format!("-s Sar11 {args}"), "")
                .unwrap_err()
                .to_string(),
            expected
        );
    }
    let saved = sar("-s Sar11 --sv-source a.sv sar.veryl", "save_state\n").unwrap();
    let restore = saved.replace("state ", "restore_state ");
    assert!(sar(PIPE, &restore)
        .unwrap_err()
        .to_string()
        .contains("incompatible checkpoint"));
}

#[test]
fn event_bridge_bus_order_deadlines_and_adc() {
    let peer = "1010\n3\n0001\n7\n0011\n10\n0100\n17\n0110\n17\n";
    assert_eq!(
        sar(EVENT, peer).unwrap(),
        "ZAMS_COSIM 0
ZAMS_COSIM 0 000000000000 0 00000000000
ZAMS_COSIM 3
ZAMS_COSIM 3 000000000000 0 00000000000
ZAMS_COSIM 7
ZAMS_COSIM 7 110000000000 0 00000000000
ZAMS_COSIM 10
ZAMS_COSIM 10 110000000000 0 00000000000
ZAMS_COSIM 17
ZAMS_COSIM 17 111000000000 0 10000000000
"
    );
}

#[test]
fn sampled_split_pads_clip_to_stop_and_require_zero_ack() {
    let args = "-s Sar11 --event --stop 3 --period 2 --split --a2d clk:1 --a2d start:1 --a2d cmp:1 --a2d rst:1 --d2a busy:1 sar.veryl";
    assert_eq!(
        sar(args, "1000\n0\n0011\n0\n0000\n0\n").unwrap(),
        "ZAMS_COSIM 0
ZAMS_COSIM 0 0 0 0
ZAMS_COSIM 2
ZAMS_COSIM 2 1 0 0
ZAMS_COSIM 3
ZAMS_COSIM 3 1 1 1
"
    );
    for peer in ["1000\n2\n", "0000\n0\n0000\n0\n0000\n3\n"] {
        assert!(sar(args, peer).is_err());
    }
}

#[test]
fn private_deadlines_do_not_open_or_sample() {
    let args = format!("{EVENT} --renew");
    assert_eq!(
        sar(&args, "0001\n-2\n-5\n17\n0011\n17\n").unwrap(),
        "ZAMS_COSIM_RENEW_V1
ZAMS_COSIM 0
ZAMS_COSIM 0 000000000000 0 00000000000
ZAMS_COSIM 2 RENEW
ZAMS_COSIM 5 RENEW
ZAMS_COSIM 17
ZAMS_COSIM 17 110000000000 0 00000000000
"
    );
    for ack in ["-0", "-17", "-18", "-2\n-2", "-2\n1", "-2\n-1", "-+2"] {
        assert!(sar(&args, &format!("0000\n{ack}\n")).is_err(), "{ack}");
    }
}

#[test]
fn malformed_peer_rejected_at_offending_frame() {
    for peer in [
        "",
        "1000",
        "1000\r\n",
        "000\n",
        "00000\n",
        " 000\n",
        "0x00\n",
        "X000\n",
        "00z0\n",
        "000Z\n",
        "0é0\n",
        "00\x000\n",
    ] {
        let mut out = Vec::new();
        assert!(
            run(
                EVENT.split_whitespace(),
                peer.as_bytes(),
                &mut out,
                Sar::load
            )
            .is_err(),
            "{peer:?}"
        );
        assert_eq!(out, b"ZAMS_COSIM 0\n");
    }
    for ack in [
        "",
        "17",
        "0\n",
        "18\n",
        "-1\n",
        "+1\n",
        " 1\n",
        "1 \n",
        "1\r\n",
        "ACK 1\n",
        "18446744073709551616\n",
        "9999999999999999999999\n",
        "1\n0000\n1\n",
        "17\n0000\n0\n",
    ] {
        let mut out = Vec::new();
        let peer = format!("0000\n{ack}");
        assert!(
            run(
                EVENT.split_whitespace(),
                peer.as_bytes(),
                &mut out,
                Sar::load
            )
            .is_err(),
            "{ack:?}"
        );
        let transcript = String::from_utf8(out).unwrap();
        assert_eq!(
            transcript.lines().count(),
            if ack.contains("0000\n") { 4 } else { 2 },
            "{ack:?}"
        );
    }
}

#[test]
fn invalid_cli_and_layout_fail_before_open() {
    for args in [
        "--protocol --event",
        "--lang vhdl -s T",
        "-s T --engine",
        "-s T --engine native",
        "-s T --engine auto --engine jit",
        "-s T --top T",
        "-s T --period 2",
        "-s T --stdio --event",
        "-s T --stop 1",
        "-s T --event",
        "-s T --bad",
        "-s T --event --stop 1 --a2d clk:1",
        "-s T --event --stop 0 --a2d busy:1",
        "-s T --event --stop -1",
        "-s T --emit-ports --event",
        "--top 1bad",
    ]
    .into_iter()
    .map(String::from)
    .chain(
        [
            "--a2d start:1",
            "--d2a busy:1",
            "--d2a clk:1",
            "--d2a done:2",
            "--d2a q:1",
            "--d2a code:+11",
            "--d2a code",
            "--period 0",
            "--period 2 --renew",
            "--stop 12",
        ]
        .map(|suffix| format!("{EVENT} {suffix}")),
    )
    .chain([
        EVENT.replace("done code", "code done"),
        EVENT.replace("done code", "done clk"),
        EVENT.replace("start:1", "start:2"),
    ]) {
        let mut out = Vec::new();
        assert!(
            run(args.split_whitespace(), &b""[..], &mut out, Sar::load).is_err(),
            "{args}"
        );
        assert!(out.is_empty(), "{args}");
    }
}

#[test]
fn standalone_pipe_checkpoint_replays_hidden_state_and_held_clock() {
    let setup = "step rst=1 clk=1\nstep rst=0 clk=0 start=1\nstep clk=1\n";
    let transcript = sar(PIPE, &format!("{setup}save_state\nquit\n")).unwrap();
    let image = transcript
        .lines()
        .last()
        .unwrap()
        .strip_prefix("state ")
        .unwrap();
    let first = "outputs dac=1024 code=0 busy=1 done=0\n";
    let tail = "step clk=1\nstep clk=0 cmp=1\nstep clk=1\n";
    let replay = sar(PIPE, &format!("restore_state {image}\nsave_state\n{tail}")).unwrap();
    assert_eq!(
        replay,
        format!("{first}state {image}\n{first}{first}outputs dac=1536 code=1024 busy=1 done=0\n")
    );
    let equivalent = setup.replace("rst=1 clk=1", "clk=1 rst=1");
    assert_eq!(
        sar(PIPE, &format!("{equivalent}save_state\n")).unwrap(),
        transcript
    );
    let continued = sar(PIPE, &format!("{setup}{tail}save_state\n")).unwrap();
    let rewound = sar(
        PIPE,
        &format!("{setup}step clk=0\nrestore_state {image}\n{tail}save_state\n"),
    )
    .unwrap();
    assert_eq!(continued.lines().last(), rewound.lines().last());
}

#[test]
fn standalone_rejects_malformed_commands_and_incompatible_images() {
    for cmd in [
        "",
        "step bad=1",
        "step done=1",
        "step clk=1 clk=0",
        "step clk=2",
        "step clk=+1",
        "step  clk=1",
        "step clk=x",
        "step clk=z",
        "step\tclk=1",
        "outputs extra",
        "restore_state",
        "restore_state 0",
        "restore_state xx",
        "restore_state ff",
        "quit x",
    ] {
        assert!(sar(PIPE, &format!("{cmd}\n")).is_err(), "{cmd}");
    }
    let saved = sar(PIPE, "step start=1 clk=1\nsave_state\n").unwrap();
    let hex = saved
        .lines()
        .last()
        .unwrap()
        .strip_prefix("state ")
        .unwrap();
    for bad in [
        &hex[2..],
        &hex[..hex.len() - 2],
        &format!("00{}", &hex[2..]),
    ] {
        assert!(sar(PIPE, &format!("restore_state {bad}\n")).is_err());
    }
    let cmd = format!("restore_state {hex}\n");
    for args in ["-s Other sar.veryl", "-s Sar11 --lang sv sar.veryl"] {
        assert!(sar(args, &cmd)
            .unwrap_err()
            .to_string()
            .contains("incompatible"));
    }
    // An incorrectly versioned backend still has to reproduce every DRIVE.
    let mut out = Vec::new();
    let error = run(
        PIPE.split_whitespace(),
        cmd.as_bytes(),
        &mut out,
        |design| {
            let mut sar = Sar::load(design)?;
            sar.trial = 8;
            Ok(sar)
        },
    )
    .unwrap_err();
    assert!(error.to_string().contains("DRIVE mismatch"));
    assert!(out.is_empty());
}

// The pad echoes data immediately and captures the same data on the rising
// clock. Its active-low asynchronous reset captures inverted data, making
// spurious retriggers on a held reset observable.
struct Pad {
    ports: Vec<Port>,
    data: u64,
    q: u64,
}

impl Pad {
    fn load(_: &Design) -> Result<Self> {
        Ok(Self {
            ports: vec![
                Port::input("d", 2),
                Port::output("echo", 2),
                Port::input("rst_n", 1),
                Port::input("clk", 1),
                Port::output("q", 2),
            ],
            data: 0,
            q: 0,
        })
    }
}

impl DigitalBackend for Pad {
    fn design_id(&self) -> &str {
        "pad"
    }
    fn ports(&self) -> &[Port] {
        &self.ports
    }
    fn settle(&mut self, inputs: &[u64]) -> Result<()> {
        self.data = inputs[0];
        Ok(())
    }
    fn commit(&mut self, edges: &Edges<'_>) -> Result<()> {
        if edges.rising(3) || edges.async_reset(2, false) {
            self.q = if edges.current[2] == 0 {
                self.data ^ 3
            } else {
                self.data
            };
        }
        Ok(())
    }
    fn output(&self, id: usize) -> Result<Logic> {
        Ok(Logic::Value(match id {
            1 => self.data,
            4 => self.q,
            _ => unreachable!(),
        }))
    }
}

#[test]
fn three_phases_distinguish_immediate_and_registered_feedback() {
    let args = "-s Pad --event --stop 2 --period 1 --split --a2d clk:1 --a2d d:2 --a2d rst_n:1 --d2a q:2 --d2a echo:2";
    let mut out = Vec::new();
    run(
        args.split_whitespace(),
        &b"1101\n0\n1011\n0\n0011\n0\n"[..],
        &mut out,
        Pad::load,
    )
    .unwrap();
    assert_eq!(
        out,
        b"ZAMS_COSIM 0
ZAMS_COSIM 0 1010 0000 1000
ZAMS_COSIM 1
ZAMS_COSIM 1 0110 1010 0110
ZAMS_COSIM 2
ZAMS_COSIM 2 0110 0110 0110
"
    );
}

#[test]
fn clockless_async_reset_first_delivery_hold_reassertion_and_replay() {
    let mut out = Vec::new();
    run(
        ["-s", "Pad"],
        &b"step d=1\nstep d=0\nsave_state\n"[..],
        &mut out,
        Pad::load,
    )
    .unwrap();
    let saved = String::from_utf8(out).unwrap();
    let image = saved
        .strip_prefix("outputs echo=1 q=2\noutputs echo=0 q=2\nstate ")
        .unwrap()
        .trim_end();
    let cmds = format!(
        "restore_state {image}\nstep d=2\nstep rst_n=1\nstep rst_n=0 d=0\nstep clk=1 d=3\n"
    );
    let mut out = Vec::new();
    run(["-s", "Pad"], cmds.as_bytes(), &mut out, Pad::load).unwrap();
    assert_eq!(
        out,
        b"outputs echo=0 q=2
outputs echo=2 q=2
outputs echo=2 q=2
outputs echo=0 q=3
outputs echo=3 q=0
"
    );
}

#[test]
fn packed_clock_and_reset_are_rejected_even_for_scalar_levels() {
    for (pin, name) in [(3, "pulse"), (2, "clear_n")] {
        for level in [0, 1, 2] {
            let mut out = Vec::new();
            let command = format!("step {name}={level}\n");
            let result = run(["-s", "Pad"], command.as_bytes(), &mut out, |design| {
                let mut pad = Pad::load(design)?;
                pad.ports[pin] = Port::input(name, 2);
                Ok(pad)
            });
            let error = result.unwrap_err().to_string();
            assert!(error.contains("scalar") && error.contains(name), "{error}");
            assert!(out.is_empty());
        }
    }
}

#[test]
fn simultaneous_falling_clock_and_active_high_reset() {
    let ports = [Port::input("clk", 1), Port::input("rst", 1)];
    let edges = Edges::new(&ports, &[1, 0], &[0, 1], false);
    assert!(edges.falling(0));
    assert!(!edges.rising(0));
    assert!(edges.async_reset(1, true));
    assert!(!edges.async_reset(1, false));
    assert!(edges.trigger_error.get().is_none());
}

#[test]
fn falling_clock_rejects_packed_inputs_even_on_one_to_zero() {
    let ports = [Port::input("pulse", 2)];
    let edges = Edges::new(&ports, &[1], &[0], false);
    assert!(!edges.falling(0));
    assert!(edges.trigger_error.get().unwrap().contains("pulse"));
}

struct Fixed(Vec<Port>, Logic);

impl DigitalBackend for Fixed {
    fn design_id(&self) -> &str {
        "fixed"
    }
    fn ports(&self) -> &[Port] {
        &self.0
    }
    fn settle(&mut self, _: &[u64]) -> Result<()> {
        Ok(())
    }
    fn commit(&mut self, _: &Edges<'_>) -> Result<()> {
        Ok(())
    }
    fn output(&self, _: usize) -> Result<Logic> {
        Ok(self.1)
    }
}

fn assert_unknown(error: &str, context: &str) {
    assert!(error.starts_with("COSIM-UNKNOWN-LOGIC:"), "{error}");
    assert!(error.contains("two-state"), "{error}");
    assert!(error.contains(context), "{error}");
    assert!(
        error.ends_with("Initialize the register or apply a reset before sampling."),
        "{error}"
    );
}

#[test]
fn scalar_unknowns_distinguish_initial_reads_from_drives() {
    for (logic, symbol) in [(Logic::X, "X"), (Logic::Z, "Z")] {
        for (flags, input, phase, tick, expected) in [
            ("--stdio", "outputs\n", "INIT", 0, ""),
            ("--stdio", "save_state\n", "INIT", 0, ""),
            ("--stdio", "step\n", "DRIVE", 1, ""),
            (
                "--event --stop 0 --d2a ready:1",
                "0\n",
                "DRIVE",
                0,
                "ZAMS_COSIM 0\n",
            ),
            (
                "--event --stop 0 --adc ready ready",
                "0\n",
                "DRIVE",
                0,
                "ZAMS_COSIM 0\n",
            ),
        ] {
            let args = format!("-s Bad {flags}");
            let mut out = Vec::new();
            let error = run(args.split_whitespace(), input.as_bytes(), &mut out, |_| {
                Ok(Fixed(vec![Port::output("ready", 1)], logic))
            })
            .unwrap_err()
            .to_string();
            assert_unknown(
                &error,
                &format!("port=ready bit=0 tick={tick} phase={phase} value={symbol}"),
            );
            assert!(error.contains(&format!("{symbol} on two-state output ready")));
            assert_eq!(out, expected.as_bytes());
        }
    }
}

#[test]
fn sense_unknowns_use_binding_order_and_port_local_bit_numbers() {
    let args = "-s T --event --stop 23 --a2d gate:1 --a2d data:64 --a2d tag:3 --d2a q:1";
    // The wire is tag[2:0], data[63:0], gate, in that order.
    for (offset, byte, location, symbol) in [
        (0, b'X', "port=tag bit=2", "X"),
        (3, b'z', "port=data bit=63", "Z"),
        (51, b'x', "port=data bit=15", "X"),
        (66, b'Z', "port=data bit=0", "Z"),
        (67, b'?', "port=gate bit=0", "unknown"),
    ] {
        let mut bad = [b'0'; 68];
        bad[offset] = byte;
        let input = format!(
            "{}\n23\n{}\n",
            "0".repeat(68),
            std::str::from_utf8(&bad).unwrap()
        );
        let mut out = Vec::new();
        let error = run(args.split_whitespace(), input.as_bytes(), &mut out, |_| {
            Ok(Fixed(
                vec![
                    Port::input("data", 64),
                    Port::output("q", 1),
                    Port::input("tag", 3),
                    Port::input("gate", 1),
                ],
                Logic::Value(1),
            ))
        })
        .unwrap_err();
        assert_unknown(
            &error.to_string(),
            &format!("{location} tick=23 phase=SENSE value={symbol}"),
        );
        assert_eq!(out, b"ZAMS_COSIM 0\nZAMS_COSIM 0 1\nZAMS_COSIM 23\n");
    }
}

// A word can be unknown at just one settle, even if the other samples
// in the same DRIVE are known.
struct Glitch {
    ports: [Port; 2],
    settles: usize,
    fail_at: usize,
    value: Logic,
}

impl DigitalBackend for Glitch {
    fn design_id(&self) -> &str {
        "glitch"
    }
    fn ports(&self) -> &[Port] {
        &self.ports
    }
    fn settle(&mut self, _: &[u64]) -> Result<()> {
        self.settles += 1;
        Ok(())
    }
    fn commit(&mut self, _: &Edges<'_>) -> Result<()> {
        Ok(())
    }
    fn output(&self, id: usize) -> Result<Logic> {
        if id == 1 && self.settles == self.fail_at {
            Ok(self.value)
        } else {
            Ok(Logic::Value(1))
        }
    }
}

#[test]
fn split_and_adc_unknown_words_abort_the_entire_drive_at_the_public_tick() {
    // Settle 1 is initial, 2 and 3 are tick 0, 4 and 5 are tick 17.
    for (fail_at, flags, first_drive) in [
        (1, "--d2a bus:4 --d2a ok:1 --split", ""),
        (4, "--d2a bus:4 --d2a ok:1 --split", "10001 10001 10001"),
        (5, "--d2a bus:4 --d2a ok:1 --split", "10001 10001 10001"),
        (5, "--d2a ok:1 --adc ok bus", "1 1 0001"),
    ] {
        for (value, symbol) in [(Logic::X, "X"), (Logic::Z, "Z")] {
            let args = format!("-s Bad --event --stop 17 {flags}");
            let mut out = Vec::new();
            let error = run(
                args.split_whitespace(),
                &b"0\n17\n0\n"[..],
                &mut out,
                |_| {
                    Ok(Glitch {
                        ports: [Port::output("ok", 1), Port::output("bus", 4)],
                        settles: 0,
                        fail_at,
                        value,
                    })
                },
            )
            .unwrap_err()
            .to_string();
            let tick = if fail_at == 1 { 0 } else { 17 };
            assert_unknown(
                &error,
                &format!("port=bus word=[3:0] tick={tick} phase=DRIVE value={symbol}"),
            );
            assert!(!error.contains("bit="), "{error}");
            let mut expected = String::from("ZAMS_COSIM 0\n");
            if tick != 0 {
                expected.push_str(&format!("ZAMS_COSIM 0 {first_drive}\nZAMS_COSIM 17\n"));
            }
            assert_eq!(out, expected.as_bytes());
        }
    }
}

#[test]
fn empty_bus_uses_only_zero_and_sampled_ticks_saturate() {
    let args = "-s Empty --event --stop 18446744073709551615 --period 18446744073709551614";
    let mut out = Vec::new();
    run(
        args.split_whitespace(),
        &b"0\n0\n0\n0\n0\n0\n"[..],
        &mut out,
        |_| Ok(Fixed(vec![], Logic::X)),
    )
    .unwrap();
    assert_eq!(
        out,
        b"ZAMS_COSIM 0
ZAMS_COSIM 0 0
ZAMS_COSIM 18446744073709551614
ZAMS_COSIM 18446744073709551614 0
ZAMS_COSIM 18446744073709551615
ZAMS_COSIM 18446744073709551615 0
"
    );
    assert!(
        run(args.split_whitespace(), &b"1\n0\n"[..], Vec::new(), |_| Ok(
            Fixed(vec![], Logic::X)
        ))
        .is_err()
    );
}

#[test]
fn adc_without_drive_pins_supports_53_bits_and_true_strobe() {
    let mut out = Vec::new();
    let args = "-s A --event --stop 0 --adc strobe code";
    run(args.split_whitespace(), &b"0\n0\n"[..], &mut out, |_| {
        Ok(Fixed(
            vec![Port::output("strobe", 1), Port::output("code", 53)],
            Logic::Value(1),
        ))
    })
    .unwrap();
    assert_eq!(
        out,
        format!("ZAMS_COSIM 0\nZAMS_COSIM 0 0 1 {}1\n", "0".repeat(52)).as_bytes()
    );
    let mut out = Vec::new();
    let result = run(args.split_whitespace(), &b""[..], &mut out, |_| {
        Ok(Fixed(
            vec![Port::output("strobe", 1), Port::output("code", 54)],
            Logic::Value(1),
        ))
    });
    assert!(result.unwrap_err().to_string().contains("1..53"));
    assert!(out.is_empty());
}

#[test]
fn invalid_backend_ports_never_emit_a_declaration() {
    for ports in [
        vec![Port::output("strobe", 0)],
        vec![Port::input("bad-name", 1)],
        vec![Port::output("code", 65)],
        vec![Port::input("a", 1), Port::output("a", 1)],
    ] {
        let mut out = Vec::new();
        let result = run(["-s", "A", "--emit-ports"], &b""[..], &mut out, |_| {
            Ok(Fixed(ports.clone(), Logic::Value(1)))
        });
        assert!(result.is_err());
        assert!(out.is_empty());
    }
}

#[test]
fn known_initial_checkpoint_restores_before_the_first_delivery() {
    let mut out = Vec::new();
    run(["-s", "Pad"], &b"save_state\n"[..], &mut out, Pad::load).unwrap();
    let saved = String::from_utf8(out).unwrap();
    let image = saved.strip_prefix("state ").unwrap().trim_end();
    let commands = format!("step d=2\nrestore_state {image}\nstep d=1\n");
    let mut out = Vec::new();
    run(["-s", "Pad"], commands.as_bytes(), &mut out, Pad::load).unwrap();
    // The restored first delivery still fires the initially asserted reset.
    assert_eq!(
        out,
        b"outputs echo=2 q=1\noutputs echo=0 q=0\noutputs echo=1 q=2\n"
    );
}

#[test]
fn unknown_or_overflowing_outputs_never_publish_partial_frames() {
    for value in [Logic::X, Logic::Z, Logic::Value(2)] {
        for flags in ["--d2a q:1", "--d2a q:1 --split", "--adc q q"] {
            let mut out = Vec::new();
            let args = format!("-s Bad --event --stop 0 {flags}");
            let result = run(args.split_whitespace(), &b"0\n0\n"[..], &mut out, |_| {
                Ok(Fixed(vec![Port::output("q", 1)], value))
            });
            assert!(result.is_err());
            assert_eq!(out, b"ZAMS_COSIM 0\n");
        }
        for command in ["outputs\n", "save_state\n"] {
            let mut out = Vec::new();
            let result = run(["-s", "Bad"], command.as_bytes(), &mut out, |_| {
                Ok(Fixed(vec![Port::output("q", 1)], value))
            });
            assert!(result.is_err(), "{command:?} with {value:?}");
            assert!(out.is_empty());
        }
    }
}

#[test]
fn individual_words_reach_64_bits_and_bus_can_be_wider() {
    let layout = Layout::new(&[Port::input("lo", 64), Port::input("hi", 3)]).unwrap();
    let bits = format!("101{}", "1".repeat(64));
    let mut levels = [0; 2];
    layout.unpack(&layout.inputs, &bits, &mut levels).unwrap();
    assert_eq!(levels, [u64::MAX, 5]);
    let mut packed = String::new();
    layout
        .pack(&layout.inputs, &mut packed, |id| Ok(levels[id]))
        .unwrap();
    assert_eq!(packed, bits);
}

#[test]
fn ascending_and_descending_64_bit_ranges_put_the_left_bound_first() {
    // Set the same HDL indices in both declarations. Backends hand the core
    // normalized words, so the right bound always has numeric weight one.
    let bit = |index| match index {
        0 | 2 | 11 | 47 => '1',
        _ => '0',
    };
    let ascending: String = (0..64).map(bit).collect(); // [0:63]
    let descending: String = (0..64).rev().map(bit).collect(); // [63:0]
    let layout = Layout::new(&[Port::input("d", 64), Port::output("q", 64)]).unwrap();
    for (bits, word) in [
        (ascending, 0xa010_0000_0001_0000),
        (descending, 0x0000_8000_0000_0805),
    ] {
        let mut levels = [0; 2];
        layout.unpack(&layout.inputs, &bits, &mut levels).unwrap();
        assert_eq!(levels, [word, 0]);
        let mut packed = String::new();
        layout
            .pack(&layout.outputs, &mut packed, |_| Ok(word))
            .unwrap();
        assert_eq!(packed, bits);
    }
}

#[test]
fn engine_selection_is_independent_of_checkpoint_identity() {
    let saved = sar(PIPE, "step clk=1 start=1\nsave_state\n").unwrap();
    for (flags, engine) in [
        ("", Engine::Auto),
        ("--engine interp", Engine::Interp),
        ("--engine jit", Engine::Jit),
        ("--engine auto", Engine::Auto),
    ] {
        let mut out = Vec::new();
        run(
            format!("{PIPE} {flags}").split_whitespace(),
            &b"step clk=1 start=1\nsave_state\n"[..],
            &mut out,
            |design| {
                assert_eq!(design.engine, engine);
                Sar::load(design)
            },
        )
        .unwrap();
        assert_eq!(out, saved.as_bytes());
    }
    assert!(Engine::Jit.use_jit(false).is_err());
    assert!(!Engine::Auto.use_jit(false).unwrap());
    assert!(Engine::Auto.use_jit(true).unwrap());
}

#[test]
fn filelist_redefinitions_precede_direct_definitions() -> Result<()> {
    let list = std::env::temp_dir().join(format!("runner-{}-defs.f", std::process::id()));
    std::fs::write(&list, r#"-DN=1 +define+N=2+EXPR=1\+2 rtl\ dir/top.sv"#)?;
    let result = run(
        ["-s", "Sar11", "-DN=3", "-F", list.to_str().unwrap()],
        &b""[..],
        Vec::new(),
        |design| {
            assert_eq!(design.defines, ["N=1", "N=2", "EXPR=1+2", "N=3"]);
            assert_eq!(
                design.sources,
                [crate::clean_canonicalize(&list)?.with_file_name("rtl dir/top.sv")]
            );
            Sar::load(design)
        },
    );
    std::fs::remove_file(list)?;
    result
}

#[test]
fn sampled_ack_is_one_literal_zero_even_at_stop() {
    let args = "-s Empty --event --stop 0 --period 2";
    for ack in ["00\n", "0", "", "ACK 0\n", "-0\n"] {
        let mut out = Vec::new();
        let input = format!("0\n{ack}");
        let result = run(args.split_whitespace(), input.as_bytes(), &mut out, |_| {
            Ok(Fixed(vec![], Logic::X))
        });
        assert!(result.is_err(), "{ack:?}");
        assert_eq!(out, b"ZAMS_COSIM 0\nZAMS_COSIM 0 0\n");
    }
}

#[test]
fn bindings_report_named_width_direction_and_coverage_errors_before_open() {
    for (bindings, expected) in [
        ("--a2d CLK:1", "unknown Input port CLK"),
        ("--a2d clk:0", "clk:0: expected 1"),
        ("--a2d clk:65", "clk:65: expected 1"),
        ("--a2d clk:1 --a2d clk:1", "duplicate binding for clk"),
        ("--a2d clk:1", "missing a2d binding for rst, start, cmp"),
    ] {
        let mut out = Vec::new();
        let args = format!("-s Sar11 --event --stop 1 {bindings}");
        let error = run(args.split_whitespace(), &b""[..], &mut out, Sar::load).unwrap_err();
        assert!(error.to_string().contains(expected), "{error}");
        assert!(out.is_empty());
    }
}

#[test]
fn truncated_private_renewal_never_opens_a_public_sample() {
    let args = format!("{EVENT} --renew");
    for reply in ["", "17", "-9", "RENEW 9\n", "7\n", "6\n"] {
        let mut out = Vec::new();
        let input = format!("0000\n-7\n{reply}");
        assert!(run(
            args.split_whitespace(),
            input.as_bytes(),
            &mut out,
            Sar::load
        )
        .is_err());
        assert!(out.ends_with(b"ZAMS_COSIM 7 RENEW\n"), "{reply:?}");
    }
}

#[test]
fn v1_remains_the_default_with_unchanged_framing() -> Result<()> {
    assert_eq!(PROTOCOL, "ZAMS_COSIM_RUNNER_V4");
    assert_eq!(sar("--protocol", "")?, "ZAMS_COSIM_RUNNER_V4\n");
    assert_eq!(
        sar(&EVENT.replace("--stop 17", "--stop 0"), "0000\n0\n")?,
        "ZAMS_COSIM 0\nZAMS_COSIM 0 000000000000 0 00000000000\n"
    );
    assert_eq!(
        sar(PIPE, "save_state\n")?,
        "state 5a43523320636630363031323032303061613365340a32396133343363306635306339356139\n"
    );
    assert!(sar(PIPE, "ZAMS_COSIM_RUNNER_V4 430f\n").is_err());
    Ok(())
}

mod v2 {
    use super::*;
    use ProtocolCapabilities as Caps;

    fn line(frame: &FrameV4) -> Vec<u8> {
        let mut bytes = Vec::new();
        frame.write_line(&mut bytes).unwrap();
        bytes
    }

    fn round_trip(frame: FrameV4) -> FrameV4 {
        let bytes = frame.encode().unwrap();
        assert_eq!(FrameV4::decode(&bytes).unwrap(), frame);
        let wire = line(&frame);
        let mut input = wire.as_slice();
        let decoded = FrameV4::read_line(&mut input).unwrap().unwrap();
        assert!(FrameV4::read_line(&mut input).unwrap().is_none());
        assert_eq!(decoded, frame);
        assert_eq!(decoded.encode().unwrap(), bytes);
        assert_eq!(line(&decoded), wire);
        decoded
    }

    #[test]
    fn mixed_logic_planes_and_backend_polarity() -> Result<()> {
        use LogicBit::{One, Zero, X, Z};
        for width in [1_u32, 8, 64, 65, 130, 1024, 1025] {
            let words = width.div_ceil(64) as usize;
            let mut aval = vec![0; words];
            let mut bval = vec![0; words];
            let mut veryl = vec![0; words];
            // Change the pattern across word boundaries to catch word swaps.
            let expected = |i: u32| [Zero, One, X, Z][((i + i / 64) % 4) as usize];
            for i in 0..width {
                let word = (i / 64) as usize;
                let bit = 1 << (i % 64);
                if matches!(expected(i), One | X) {
                    aval[word] |= bit;
                }
                if matches!(expected(i), X | Z) {
                    bval[word] |= bit;
                }
                if matches!(expected(i), One | Z) {
                    veryl[word] |= bit;
                }
            }
            let bits = LogicVector::new(width, aval, bval.clone())?;
            assert_eq!(bits, LogicVector::from_veryl(width, veryl, bval)?);
            let FrameV4::Sense { values, .. } = round_trip(FrameV4::Sense {
                tick: u64::MAX,
                values: vec![PortValue::Logic(bits)],
            }) else {
                unreachable!()
            };
            let PortValue::Logic(bits) = &values[0] else {
                unreachable!()
            };
            assert_eq!(bits.width(), width);
            for i in 0..width {
                assert_eq!(bits.bit(i), Some(expected(i)));
            }
            assert_eq!(bits.bit(width), None);
        }
        Ok(())
    }

    #[test]
    fn golden_drive_line_and_exact_analog_bits() {
        let net = NortonNet {
            up: 0.,
            down: 0.,
            cap: 0.,
            g_eq: f64::from_bits(1),
            i_eq: -0.0,
        };
        let frame = FrameV4::Drive {
            tick: 42,
            values: vec![
                PortValue::Real(-0.0),
                PortValue::Real(0.0),
                PortValue::Real(f64::from_bits(1)),
                PortValue::Norton(net),
                PortValue::Norton(NortonNet::OPEN),
                PortValue::Norton(NortonNet {
                    up: 0.,
                    down: 0.,
                    cap: 0.,
                    g_eq: 0.0,
                    i_eq: -1.0,
                }),
            ],
        };
        assert_eq!(
            line(&frame),
            concat!(
                "ZAMS_COSIM_RUNNER_V4 44",
                "000000000000002a",
                "00000006",
                "528000000000000000",
                "520000000000000000",
                "520000000000000001",
                "4e00000000000000000000000000000000000000000000000180000000000000000000000000000000",
                "4e00000000000000000000000000000000000000000000000000000000000000000000000000000000",
                "4e000000000000000000000000000000000000000000000000bff00000000000000000000000000000\n"
            )
            .as_bytes()
        );
        let FrameV4::Drive { values, .. } = round_trip(frame) else {
            unreachable!()
        };
        use PortValue::{Norton, Real};
        let [Real(neg), Real(pos), Real(tiny), Norton(pair), Norton(open), Norton(source)] =
            values.as_slice()
        else {
            unreachable!()
        };
        assert_eq!(neg.to_bits(), (-0.0f64).to_bits());
        assert_eq!(pos.to_bits(), 0);
        assert_ne!(values[0], values[1]);
        assert_eq!(tiny.to_bits(), 1);
        assert_eq!(pair.g_eq.to_bits(), net.g_eq.to_bits());
        assert_eq!(pair.i_eq.to_bits(), net.i_eq.to_bits());
        assert!(open.is_open());
        assert!(!source.is_open());
        let signed_open = NortonNet {
            up: 0.,
            down: 0.,
            cap: 0.,
            g_eq: -0.0,
            i_eq: 0.0,
        };
        assert!(signed_open.is_open());
        assert_ne!(signed_open, NortonNet::OPEN);
    }

    #[test]
    fn reject_invalid_analog_values_on_both_sides_of_codec() {
        let reject = |value: PortValue, field: usize, invalid: f64| {
            let frame = FrameV4::Drive {
                tick: 0,
                values: vec![value.clone()],
            };
            let mut out = Vec::new();
            assert!(frame.write_line(&mut out).is_err());
            assert!(out.is_empty());

            let valid = match value {
                PortValue::Real(_) => PortValue::Real(0.0),
                _ => PortValue::Norton(NortonNet::OPEN),
            };
            let mut bytes = FrameV4::Drive {
                tick: 0,
                values: vec![valid],
            }
            .encode()
            .unwrap();
            let offset = 1 + 8 + 4 + 1 + field * 8;
            bytes[offset..offset + 8].copy_from_slice(&invalid.to_be_bytes());
            assert!(FrameV4::decode(&bytes).is_err());
        };
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            reject(PortValue::Real(bad), 0, bad);
            reject(
                PortValue::Norton(NortonNet {
                    up: 0.,
                    down: 0.,
                    cap: 0.,
                    g_eq: 1.0,
                    i_eq: bad,
                }),
                1,
                bad,
            );
        }
        for bad in [
            -f64::from_bits(1),
            -1.0,
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ] {
            reject(
                PortValue::Norton(NortonNet {
                    up: 0.,
                    down: 0.,
                    cap: 0.,
                    g_eq: bad,
                    i_eq: 0.0,
                }),
                0,
                bad,
            );
        }
    }

    #[test]
    fn checkpoint_replays_the_exact_boundary_and_rejects_wrong_versions() -> Result<()> {
        let state = CheckpointV4 {
            tick: 123,
            sense: vec![
                PortValue::Logic(LogicVector::new(65, vec![6, 1], vec![12, 1])?),
                PortValue::Real(-0.0),
            ],
            drive: vec![
                PortValue::Norton(NortonNet {
                    up: 0.,
                    down: 0.,
                    cap: 0.,
                    g_eq: 0.03,
                    i_eq: -f64::from_bits(1),
                }),
                PortValue::Real(f64::MAX),
            ],
        };
        let checkpoint = FrameV4::Checkpoint(state.clone());
        let mut bytes = checkpoint.encode()?;
        assert_eq!(&bytes[..2], b"K\x03");
        let FrameV4::Checkpoint(restored) = round_trip(checkpoint) else {
            unreachable!()
        };
        let replay = |s: CheckpointV4| {
            [
                line(&FrameV4::Sense {
                    tick: s.tick,
                    values: s.sense,
                }),
                line(&FrameV4::Drive {
                    tick: s.tick,
                    values: s.drive,
                }),
            ]
        };
        assert_eq!(replay(state), replay(restored));
        for len in 0..bytes.len() {
            assert!(FrameV4::decode(&bytes[..len]).is_err());
        }
        bytes[1] = 2;
        assert!(FrameV4::decode(&bytes).is_err());
        Ok(())
    }

    #[test]
    fn both_peers_reject_unsupported_requests_before_data() {
        let offer = layout::offer(10, false, &["a:129".into()], &["b:real".into()]);
        for bad in [
            "",
            "ZAMS_COSIM_RUNNER_V1",
            "ZAMS_COSIM_RUNNER_V2",
            &offer.replace("07", "00"),
            &offer.replace("129", "128"),
            &offer.replace(":0000000000000000", ""),
        ] {
            let mut request = vec![];
            assert!(
                BridgeV4::connect(format!("{bad}\n").as_bytes(), &mut request, &offer).is_err()
            );
            assert!(request.is_empty());
            assert!(BridgeV4::accept(format!("{bad}\n").as_bytes(), Vec::new(), &offer).is_err());
        }
    }

    #[test]
    fn full_bridge_requires_one_handshake_before_sense_and_drive() -> Result<()> {
        let offer = layout::offer(1, false, &["d:129".into()], &["q:129".into()]);
        let digest = digest(&offer);
        let bits = LogicVector::new(129, vec![1 << 63, 0, 1], vec![1 << 63, 1, 1])?;
        for (i, b) in [(63, LogicBit::X), (64, LogicBit::Z), (128, LogicBit::X)] {
            assert_eq!(bits.bit(i), Some(b));
        }
        let values = vec![PortValue::Logic(bits)];
        let sense = FrameV4::Sense {
            tick: 7,
            values: values.clone(),
        };
        let drive = FrameV4::Drive { tick: 7, values };
        let input = [format!("{digest}\n").into_bytes(), line(&sense)].concat();
        let mut out = vec![];
        let mut runner = BridgeV4::accept(input.as_slice(), &mut out, &offer)?;
        assert_eq!(runner.receive()?, Some(sense));
        runner.send(&drive)?;
        let mut host = BridgeV4::connect(out.as_slice(), Vec::new(), &offer)?;
        assert_eq!(host.receive()?, Some(drive));
        Ok(())
    }

    #[test]
    fn negotiated_subset_applies_to_send_receive_and_checkpoints() -> Result<()> {
        let offer = layout::offer(1000, false, &[], &[]);
        let mut wire = format!("{}\n", digest(&offer)).into_bytes();
        let bad = FrameV4::Checkpoint(CheckpointV4 {
            tick: 0,
            sense: vec![],
            drive: vec![],
        });
        bad.write_line(&mut wire)?;
        let mut runner = BridgeV4::accept(wire.as_slice(), Vec::new(), &offer)?;
        assert!(runner.receive().is_err());
        assert!(runner.send(&bad).is_err());
        assert!(Caps::TWO_STATE_ONLY.negotiate(Caps::FULL).is_err());
        Ok(())
    }

    #[test]
    fn malformed_or_noncanonical_frames_fail_closed() -> Result<()> {
        assert!(LogicVector::new(0, vec![], vec![]).is_err());
        assert!(LogicVector::new(65, vec![1], vec![0, 1]).is_err());
        assert!(LogicVector::new(1, vec![2], vec![0]).is_err());
        assert!(LogicVector::new(65, vec![0, 0], vec![0, 2]).is_err());
        for bad in [
            "ZAMS_COSIM_RUNNER_V2 4300\n",
            "ZAMS_COSIM_RUNNER_V4 4300",
            "ZAMS_COSIM_RUNNER_V4 4300\r\n",
            "ZAMS_COSIM_RUNNER_V4 430F\n",
            "ZAMS_COSIM_RUNNER_V4 430\n",
            "ZAMS_COSIM_RUNNER_V4  4300\n",
            "ZAMS_COSIM_RUNNER_V4 4310\n",
            "ZAMS_COSIM_RUNNER_V4 430000\n",
            "ZAMS_COSIM_RUNNER_V4 ff\n",
        ] {
            assert!(FrameV4::read_line(&mut bad.as_bytes()).is_err(), "{bad:?}");
        }
        let mut bytes = FrameV4::Sense {
            tick: 0,
            values: vec![PortValue::Logic(LogicVector::new(1, vec![1], vec![1])?)],
        }
        .encode()?;
        *bytes.last_mut().unwrap() = 2;
        assert!(FrameV4::decode(&bytes).is_err());
        bytes[14..18].copy_from_slice(&u32::MAX.to_be_bytes());
        assert!(FrameV4::decode(&bytes).is_err());
        bytes[9..13].copy_from_slice(&u32::MAX.to_be_bytes());
        assert!(FrameV4::decode(&bytes).is_err());
        Ok(())
    }
}

#[test]
fn table_9_2_all_four_state_transitions() {
    use LogicBit::{One, Zero, X, Z};
    use SignalEdge::{Falling, Rising};
    let levels = [Zero, One, X, Z];
    let pos = Some(Rising);
    let neg = Some(Falling);
    let table = [
        [None, pos, pos, pos],
        [neg, None, neg, neg],
        [neg, pos, None, None],
        [neg, pos, None, None],
    ];
    for (old, row) in levels.into_iter().zip(table) {
        for (new, edge) in levels.into_iter().zip(row) {
            assert_eq!(SignalEdge::between(old, new), edge, "{old:?} -> {new:?}");
        }
    }
}

#[test]
fn both_transports_fire_initial_edges_once_and_preserve_masks() -> Result<()> {
    struct Probe([Port; 2], u64);
    impl DigitalBackend for Probe {
        fn design_id(&self) -> &str {
            "edge-probe"
        }
        fn ports(&self) -> &[Port] {
            &self.0
        }
        fn settle(&mut self, _: &[u64]) -> Result<()> {
            Ok(())
        }
        fn commit(&mut self, e: &Edges<'_>) -> Result<()> {
            if e.falling(0) {
                self.1 ^= 1;
            }
            if e.rising(0) {
                self.1 ^= 2;
            }
            Ok(())
        }
        fn output(&self, _: usize) -> Result<Logic> {
            Ok(Logic::Value(self.1))
        }
    }
    impl TypedBackend for Probe {
        fn settle_typed(&mut self, _: &[LogicVector], _: Option<&[LogicVector]>) -> Result<()> {
            Ok(())
        }
        fn output_typed(&self, _: usize) -> Result<LogicVector> {
            LogicVector::new(2, vec![self.1], vec![0])
        }
    }
    let probe = || Probe([Port::input("clk", 1), Port::output("q", 2)], 0);
    for (first, q) in [(0, 1), (1, 2)] {
        let args = "-s Probe --event --stop 1 --a2d clk:1 --d2a q:2";
        let mut out = Vec::new();
        run(
            args.split_whitespace(),
            format!("{first}\n1\n{first}\n1\n").as_bytes(),
            &mut out,
            |_| Ok(probe()),
        )?;
        assert_eq!(
            String::from_utf8(out)?,
            format!("ZAMS_COSIM 0\nZAMS_COSIM 0 {q:02b}\nZAMS_COSIM 1\nZAMS_COSIM 1 {q:02b}\n")
        );

        let mut input = Vec::new();
        let offer = layout::offer(1000, false, &["clk:1".into()], &["q:2".into()]);
        let hash = digest(&offer);
        input.extend(format!("{hash}\n").bytes());
        // Held level, then 0/1 -> X, X -> Z, and Z -> 0.
        let samples = [
            (first, 0, q),
            (first, 0, q),
            (1, 1, 3),
            (0, 1, 3),
            (0, 0, 2),
        ];
        for (tick, (a, b, _)) in samples.into_iter().enumerate() {
            FrameV4::Sense {
                tick: tick as u64,
                values: vec![PortValue::Logic(LogicVector::new(1, vec![a], vec![b])?)],
            }
            .write_line(&mut input)?;
        }
        let mut out = Vec::new();
        typed::run_stream(
            probe(),
            1000,
            None,
            None,
            false,
            false,
            (&[], false, || Ok(probe())),
            (input.as_slice(), &mut out),
        )?;
        let mut frames = out
            .strip_prefix(format!("{offer}\n{hash}\n").as_bytes())
            .unwrap();
        for (tick, (_, _, expected)) in samples.into_iter().enumerate() {
            assert_eq!(
                FrameV4::read_line(&mut frames)?,
                Some(FrameV4::Drive {
                    tick: tick as u64,
                    values: vec![PortValue::Logic(LogicVector::new(
                        2,
                        vec![expected],
                        vec![0]
                    )?)]
                })
            );
        }
        assert!(frames.is_empty());
    }
    Ok(())
}

#[test]
fn standalone_overflow_only_rejects_save_and_restore_restarts_history() -> Result<()> {
    // 512 x 64 input bits per record cross 32 MiB in 1024 steps.
    let session = |input: &str, out: &mut Vec<u8>| {
        run(["-s", "Wide"], input.as_bytes(), out, |_| {
            let mut ports: Vec<_> = (0..512).map(|i| Port::input(format!("i{i}"), 64)).collect();
            ports.push(Port::output("q", 1));
            Ok(Fixed(ports, Logic::Value(1)))
        })
    };
    let steps = "step\n".repeat(1030);
    let mut out = Vec::new();
    let err = session(&format!("{steps}save_state\n"), &mut out)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("standalone checkpoint journal limit") && err.contains("1030"),
        "{err}"
    );
    assert_eq!(out, "outputs q=1\n".repeat(1030).as_bytes());

    out.clear();
    session("save_state\n", &mut out)?;
    let state = String::from_utf8(out)?;
    let mut out = Vec::new();
    session(&format!("{steps}restore_{state}save_state\n"), &mut out)?;
    assert_eq!(
        String::from_utf8(out)?,
        "outputs q=1\n".repeat(1031) + &state
    );
    Ok(())
}

#[test]
fn shared_v3_golden() -> Result<()> {
    let frame = FrameV4::Drive {
        tick: 42,
        values: vec![
            PortValue::Logic(LogicVector::new(
                129,
                vec![1 << 63, 0, 1],
                vec![1 << 63, 1, 1],
            )?),
            PortValue::Norton(NortonNet {
                up: 0.25,
                down: 0.125,
                g_eq: 0.5,
                i_eq: -1.,
                cap: 1e-12,
            }),
        ],
    };
    let mut bytes = Vec::new();
    frame.write_line(&mut bytes)?;
    assert_eq!(
        bytes,
        include_bytes!("../../../crates/zams-cli/src/cosim/v4.golden")
    );
    Ok(())
}

#[test]
fn multi_island_requires_explicit_v3_opt_in() -> Result<()> {
    let full = ProtocolCapabilities::FULL;
    assert_eq!(full.flags(), 0x77);
    let legacy = ProtocolCapabilities {
        multi_island: false,
        ..full
    };
    assert!(legacy
        .negotiate(full)
        .unwrap_err()
        .to_string()
        .contains("multi_island"));
    assert_eq!(full.negotiate(legacy)?, legacy);
    for (enabled, mask) in [(false, "07"), (true, "17")] {
        let offer = layout::offer_with_islands(1000, false, &[], &[], enabled);
        assert_eq!(offer, format!("{PROTOCOL_V4} {mask} 1000 0"));
        let mut reply = vec![];
        let input = format!("{}\n", digest(&offer));
        let peer = BridgeV4::accept(input.as_bytes(), &mut reply, &offer)?;
        assert_eq!(peer.capabilities().multi_island, enabled);
        let mut request = vec![];
        let other = layout::offer_with_islands(1000, false, &[], &[], !enabled);
        assert!(BridgeV4::connect(reply.as_slice(), &mut request, &other).is_err());
        assert!(request.is_empty());
    }
    Ok(())
}
