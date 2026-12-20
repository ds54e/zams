use std::{
    fs,
    io::Write,
    path::{Path, PathBuf},
    process::{Command, Output, Stdio},
    sync::Arc,
};
// Keep the old interpreter as a private reference for the controller regressions.
mod veryl {
    #[path = "reference/mod.rs"]
    pub mod native;
}
use veryl::native::VerylRunner;
use zams_vams::{PortDir, VerylPort, VerylProject};

const SAR: &str = include_str!("veryl/sar.veryl");
const FIXTURES: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/veryl");

fn parse(src: &str) -> VerylRunner {
    VerylRunner::parse("test.veryl", src, "M").unwrap()
}

fn sar() -> VerylRunner {
    VerylRunner::parse("sar.veryl", SAR, "Sar11").unwrap()
}

fn pulse(dut: &mut VerylRunner, cmp: u64) {
    dut.step(&[("clk", 0), ("cmp", cmp)]).unwrap();
    dut.step(&[("clk", 1)]).unwrap();
}

fn start(dut: &mut VerylRunner) {
    dut.step(&[("rst", 1), ("clk", 1)]).unwrap();
    assert_eq!(
        dut.outputs().map(|(_, v)| v).collect::<Vec<_>>(),
        [0, 0, 0, 0]
    );
    dut.step(&[("rst", 0), ("start", 1)]).unwrap();
    pulse(dut, 0);
    dut.step(&[("start", 0)]).unwrap();
}

#[test]
fn exhaustive_sar_trials_and_single_cycle_done() {
    let mut dut = sar();
    for vin in 0..2048 {
        start(&mut dut);
        for bit in (0..11).rev() {
            let trial = (vin >> (bit + 1) << (bit + 1)) | (1 << bit);
            assert_eq!(dut.output("dac"), Some(trial));
            assert_eq!(dut.output("busy"), Some(1));
            assert_eq!(dut.output("done"), Some(0));
            pulse(&mut dut, u64::from(vin >= trial));
            assert_eq!(dut.output("code"), Some(vin >> bit << bit));
        }
        assert_eq!(dut.output("dac"), Some(vin));
        assert_eq!(dut.output("done"), Some(1));
        assert_eq!(dut.output("busy"), Some(0));
        pulse(&mut dut, 0);
        assert_eq!(dut.output("done"), Some(0));
        assert_eq!(dut.output("code"), Some(vin));
        dut.step(&[("clk", 0)]).unwrap();
    }
}

#[test]
fn restore_during_conversion_from_elaborated_project() {
    let project = VerylProject::discover(FIXTURES).unwrap().unwrap();
    let plan = Arc::new(project.compilation_plan().unwrap());
    let pins = ["clk", "rst", "start", "cmp", "dac", "code", "busy", "done"].map(String::from);
    let top = plan.elaborate("sar11", &pins).unwrap().top.unwrap();
    let mut dut = VerylRunner::load(&top.source, &top.name).unwrap();
    assert_eq!(dut.ports(), top.ports);
    start(&mut dut);
    let vin = 0x5b6;
    for bit in (6..11).rev() {
        pulse(&mut dut, (vin >> bit) & 1);
    }
    let image = dut.save_state();
    let mut restored = VerylRunner::load(Path::new(FIXTURES).join("Veryl.toml"), "sar11").unwrap();
    restored.restore_state(&image).unwrap();
    assert_eq!(restored.save_state(), image);
    assert_eq!(restored.output("dac"), Some((vin & !63) | 32));
    restored.step(&[("clk", 1)]).unwrap();
    assert_eq!(
        restored.save_state(),
        image,
        "must not recapture on held high"
    );
    for bit in (0..6).rev() {
        let input = (vin >> bit) & 1;
        for clk in [0, 1] {
            for machine in [&mut dut, &mut restored] {
                machine.step(&[("clk", clk), ("cmp", input)]).unwrap();
            }
            assert_eq!(dut.save_state(), restored.save_state());
        }
    }
    assert_eq!(restored.output("code"), Some(vin));
    assert_eq!(restored.output("done"), Some(1));
    let end = restored.save_state();
    let mut bad = image.clone();
    bad[13] ^= 1;
    for invalid in [
        &bad[..],
        &image[..image.len() - 1],
        &parse("module M {}").save_state(),
    ] {
        assert!(restored.restore_state(invalid).is_err());
        assert_eq!(restored.save_state(), end);
    }
}

#[test]
fn pll_divider_and_pad_observe_old_registers_and_settled_inputs() {
    let mut dut = parse(
        r#"module M(clk: input clock, rst_n: input reset, enable: input bit,
        count: output bit<3>, divided: output bit, oe: output bit, pad: output logic) {
        var gate: bit;
        var request: bit;
        assign pad = gate & divided;
        assign gate = request && oe;
        assign request = enable && rst_n;
        always_ff (clk, rst_n) {
            if_reset {count = '0; divided = 0;}
            else if request {
                count += 1;
                if count == 7 {divided = !divided;}
            }
        }
        always_ff {
            if_reset {oe = 0;}
            else {oe = divided;}
        }
    }"#,
    );
    dut.step(&[("rst_n", 0)]).unwrap();
    for cycle in 1..=17 {
        dut.step(&[("clk", 0)]).unwrap();
        dut.step(&[("clk", 1), ("rst_n", 1), ("enable", 1)])
            .unwrap();
        assert_eq!(dut.output("count"), Some(cycle % 8));
        assert_eq!(dut.output("divided"), Some(cycle / 8 % 2));
        assert_eq!(dut.output("oe"), Some((cycle - 1) / 8 % 2));
        assert_eq!(dut.output("pad"), Some(u64::from((9..16).contains(&cycle))));
    }
    dut.step(&[("rst_n", 0)]).unwrap();
    assert_eq!(dut.output("count"), Some(0));
}

#[test]
fn falling_edge_sync_reset_partial_writes_and_atomic_failures() {
    let mut dut = parse(
        r#"module M(clk: input clock_negedge, rst: input reset_sync_low,
        pos: input logic<4>, q: output logic<8>) {
        always_ff {
            if_reset {q = '1;}
            else {
                q[7:4] = q[3:0];
                q[pos] = 0;
            }
        }
    }"#,
    );
    dut.step(&[("clk", 1)]).unwrap();
    assert_eq!(dut.output("q"), Some(0));
    dut.step(&[("clk", 0)]).unwrap();
    assert_eq!(dut.output("q"), Some(255));
    dut.step(&[("rst", 1), ("clk", 1)]).unwrap();
    let image = dut.save_state();
    for bad in [
        vec![("clk", 0), ("pos", 8)],
        vec![("q", 1)],
        vec![("clk", 2)],
        vec![("clk", 1), ("clk", 0)],
    ] {
        assert!(dut.step(&bad).is_err());
        assert_eq!(dut.save_state(), image);
    }
    dut.step(&[("clk", 0)]).unwrap();
    assert_eq!(dut.output("q"), Some(254));
    dut.step(&[("clk", 1), ("pos", 2)]).unwrap();
    dut.step(&[("clk", 0)]).unwrap();
    assert_eq!(dut.output("q"), Some(0xea));
}

#[test]
fn blocking_defaults_switch_and_widths() {
    let mut dut = parse(
        r#"module M(x: input logic<64>, shift: input logic<7>, sel: input bit<2>,
        q: output logic<64>, out: output bit<8>) {
        const LIMIT: u32 = 2 * (5 + 1);
        let low = x[7:0];
        always_comb {
            q = x << shift;
            switch {
                sel == 0: q = q + 1;
                sel == 1, sel == 2: q = (x / 3) % LIMIT;
                default: q = '1;
            }
            out[7:4] = {low[1:0], low[7:6]};
            out[3:0] = if !sel || x >= LIMIT { ~low[3:0] } else { 4'hf };
        }
    }"#,
    );
    dut.step(&[("x", u64::MAX)]).unwrap();
    assert_eq!(dut.output("q"), Some(0));
    dut.step(&[("x", 0x81), ("shift", 64)]).unwrap();
    assert_eq!(dut.output("q"), Some(1));
    assert_eq!(dut.output("out"), Some(0x6e));
    for sel in [1, 2] {
        dut.step(&[("sel", sel)]).unwrap();
        assert_eq!(dut.output("q"), Some(7));
    }
    dut.step(&[("sel", 3)]).unwrap();
    assert_eq!(dut.output("q"), Some(u64::MAX));
}

#[test]
fn rejects_unsupported_or_stateful_logic_at_compile_time() {
    for (source, reason) in [
        ("module M(\n a: input logic<65>) {}", "64"),
        ("module M(\n a: inout tri logic) {}", "inout"),
        ("module M {\n var x: bit<80>; }", "64"),
        ("module M {\n always_latch { } }", "always_latch"),
        ("module M {\n always @(posedge clk) {} }", "always"),
        ("module M {\n initial {} }", "initial"),
        ("module M {\n inst a: Foo (); }", "inst"),
        ("module M {\n always_ff { } }", "clock"),
        ("module M(a: input bit) {\n assign a = 0; }", "input"),
        ("module M(q: output bit) {\n assign q = #5 1; }", "delay"),
        ("module M(q: output bit) {\n assign q = 1'bx; }", "literal"),
        (
            "module M(q: output bit) {\n assign q = {64'd0,1'b1}; }",
            "64",
        ),
        ("module M(q: output bit) {\n assign q = q[1]; }", "index"),
        (
            "module M(q: output bit) {\n assign q = 0; assign q = 1; }",
            "multiple drivers",
        ),
        (
            "module M(q: output bit) {\n always_comb { if 1 {q=1;} } }",
            "latch",
        ),
        (
            "module M(q: output bit<4>) {\n always_comb {q[2:0]=0;} }",
            "latch",
        ),
        (
            "module M(q: output bit) {\n always_comb { switch { 1: q=1; } } }",
            "latch",
        ),
        (
            "module M(clk: input clock, q: output bit) {\n always_ff { q <= 1; } }",
            "assignment",
        ),
        (
            "module M {\n var a: bit; var b: bit; assign a = b; assign b = ~a; }",
            "feedback",
        ),
    ] {
        let err = VerylRunner::parse("broken.veryl", source, "M")
            .err()
            .expect(source);
        assert!(
            err.contains("broken.veryl:2:") && err.contains(reason),
            "{source} -> {err}"
        );
    }
}

struct ReferencePeer(PathBuf);

impl Drop for ReferencePeer {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

impl ReferencePeer {
    fn build() -> Self {
        let dir = std::env::temp_dir().join(format!(
            "veryl-reference-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir(&dir).unwrap();
        let peer = Self(dir);
        let output = Command::new("rustc")
            .arg("--edition=2021")
            .arg(Path::new(FIXTURES).join("peer.rs"))
            .arg("-o")
            .arg(peer.executable())
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        peer
    }

    fn executable(&self) -> PathBuf {
        self.0.join(format!("peer{}", std::env::consts::EXE_SUFFIX))
    }

    fn run(&self, args: &[&str], stdin: &str) -> Output {
        let mut child = Command::new(self.executable())
            .env("PATH", "")
            .current_dir(FIXTURES)
            .args(args)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        child
            .stdin
            .take()
            .unwrap()
            .write_all(stdin.as_bytes())
            .unwrap();
        child.wait_with_output().unwrap()
    }
}

#[test]
fn explicit_project_never_runs_a_parent_controller() {
    let peer = ReferencePeer::build();
    let parent = std::env::temp_dir().join(format!("veryl-parent-{}", std::process::id()));
    let child = parent.join("child");
    fs::create_dir(&parent).unwrap();
    fs::create_dir(&child).unwrap();
    let manifest = parent.join("Veryl.toml");
    fs::write(&manifest, include_str!("veryl/Veryl.toml")).unwrap();
    fs::write(parent.join("sar.veryl"), SAR).unwrap();

    let run = |path: &Path| {
        peer.run(
            &["--top", "Sar11", "--emit-ports", path.to_str().unwrap()],
            "",
        )
    };
    for path in [&parent, &manifest] {
        let out = run(path);
        assert!(out.status.success() && !out.stdout.is_empty(), "{out:?}");
    }
    let missing = child.join("Veryl.toml");
    for path in [&child, &missing] {
        let out = run(path);
        assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
        let error = String::from_utf8_lossy(&out.stderr);
        assert!(error.contains(missing.to_str().unwrap()), "{error}");
    }
    fs::remove_dir_all(parent).unwrap();
}

#[test]
fn standalone_pipe_checkpoint_continues_in_another_process() {
    let peer = ReferencePeer::build();
    let args = ["--top", "Sar11", "--stdio", "sar.veryl"];
    let result = peer.run(
        &args,
        "step rst=1 clk=1\nstep rst=0 clk=0 start=1\nstep clk=1\nsave_state\nquit\n",
    );
    assert!(result.status.success(), "{:?}", result);
    let stdout = String::from_utf8(result.stdout).unwrap();
    let image = stdout
        .lines()
        .last()
        .unwrap()
        .strip_prefix("state ")
        .unwrap();
    let output = peer.run(
        &args,
        &format!("restore_state {image}\nstep clk=1\nstep clk=0 cmp=1\nstep clk=1\n"),
    );
    assert!(output.status.success(), "{:?}", output);
    let first = "outputs dac=1024 code=0 busy=1 done=0\n";
    assert_eq!(
        String::from_utf8(output.stdout).unwrap(),
        format!("{first}{first}{first}outputs dac=1536 code=1024 busy=1 done=0\n")
    );
}

#[test]
fn event_bridge_bus_order_deadlines_and_adc() {
    let peer = ReferencePeer::build();
    let args = [
        "-s",
        "Sar11",
        "--event",
        "--stop",
        "17",
        "--a2d",
        "start:1",
        "--a2d",
        "clk:1",
        "--a2d",
        "cmp:1",
        "--a2d",
        "rst:1",
        "--d2a",
        "dac:11",
        "--d2a",
        "busy:1",
        "--adc",
        "done",
        "code",
        "sar.veryl",
    ];
    let result = peer.run(&args, "1010\n3\n0001\n7\n0011\n10\n0100\n17\n0110\n17\n");
    assert!(result.status.success(), "{:?}", result);
    assert_eq!(
        String::from_utf8(result.stdout).unwrap(),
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
    for input in ["0x00\n", "1000\n0\n", "1000\n18\n", "1000\n"] {
        assert!(!peer.run(&args, input).status.success());
    }
}

#[test]
fn selection_expressions_short_circuit_and_checked_arithmetic() {
    let mut dut = parse(
        r#"module M(x: input bit<4>, y: output bit<4>, z: output bit) {
        const K: bit<4>=4'h9;
        let tmp = case x { 0: K, 1, 2: x ^ K, default: K / x, };
        assign y = switch {
            x == 0: tmp,
            x <: 3: tmp & 4'b0111,
            default: if x >: 7 ? 4'd0 : tmp,
        };
        assign z = x == 0 || (K % x == 0 && ^x);
    }"#,
    );
    for x in 0..16 {
        dut.step(&[("x", x)]).unwrap();
        let y = match x {
            0 => 9,
            1 | 2 => (9 ^ x) & 7,
            3..=7 => 9 / x,
            _ => 0,
        };
        assert_eq!(dut.output("y"), Some(y));
        assert_eq!(
            dut.output("z"),
            Some(u64::from(x == 0 || (9 % x == 0 && x.count_ones() % 2 == 1)))
        );
    }
    let mut checked = parse("module M(x: input bit, y: output bit) { assign y = 1 / !x; }");
    let state = checked.save_state();
    let err = checked.step(&[("x", 1)]).unwrap_err();
    assert!(err.contains("test.veryl:1: division by zero"), "{err}");
    assert_eq!(checked.save_state(), state);
}

#[test]
fn sampled_split_pads_capture_immediate_and_registered_drives() {
    let peer = ReferencePeer::build();
    let args = [
        "-s",
        "Sar11",
        "--event",
        "--stop",
        "3",
        "--period",
        "2",
        "--split",
        "--a2d",
        "clk:1",
        "--a2d",
        "start:1",
        "--a2d",
        "cmp:1",
        "--a2d",
        "rst:1",
        "--d2a",
        "busy:1",
        "sar.veryl",
    ];
    let result = peer.run(&args, "1000\n0\n0011\n0\n0000\n0\n");
    assert!(result.status.success(), "{:?}", result);
    assert_eq!(
        String::from_utf8(result.stdout).unwrap(),
        "ZAMS_COSIM 0
ZAMS_COSIM 0 0 0 0
ZAMS_COSIM 2
ZAMS_COSIM 2 1 0 0
ZAMS_COSIM 3
ZAMS_COSIM 3 1 1 1
"
    );
}

#[test]
fn restore_preserves_async_reset_history_and_source_identity() {
    let src =
        "module M(clk: input clock, rst: input reset_async_high, d: input bit, q: output bit) {
        always_ff { if_reset {q=d;} else {q=!d;} }
    }";
    let mut dut = parse(src);
    dut.step(&[("rst", 1), ("d", 1)]).unwrap();
    let image = dut.save_state();
    dut.step(&[("clk", 1), ("d", 0)]).unwrap();
    assert_eq!(dut.output("q"), Some(0));
    dut.restore_state(&image).unwrap();
    dut.step(&[("rst", 1), ("d", 0)]).unwrap();
    assert_eq!(dut.output("q"), Some(1));
    let mut other = parse(&src.replace("q=!d", "q=d"));
    assert!(other.restore_state(&image).is_err());
}

#[test]
fn two_state_case_coverage_distinguishes_repeated_labels_from_complete_decodes() {
    let source = r#"module M(sel: input bit<2>, q: output bit<2>) {
        let next = if sel == 0 { 1 } else if sel == 1 { 2 } else { 3 };
        always_comb {
            case sel {
                0, 1: q = next;
                2: q = next;
                3: q = 0;
            }
        }
    }"#;
    let mut dut = parse(source);
    for sel in 0..4 {
        dut.step(&[("sel", sel)]).unwrap();
        assert_eq!(dut.output("q"), Some((sel + 1) % 4));
    }
    for replacement in ["1", "4"] {
        let bad = source.replace("3: q", &format!("{replacement}: q"));
        let error = VerylRunner::parse("decode.veryl", &bad, "M").err().unwrap();
        assert!(error.contains("latch"), "{error}");
    }
}

#[test]
fn simultaneous_clocks_swap_old_values_and_restore_both_edge_histories() {
    let mut dut = parse(
        "module M(a: input clock, b: input clock_negedge, x: output bit, y: output bit) {
            always_ff (a) { x = !y; }
            always_ff (b) { y = x; }
        }",
    );
    dut.step(&[("b", 1)]).unwrap();
    let image = dut.save_state();
    for _ in 0..2 {
        dut.step(&[("a", 1), ("b", 0)]).unwrap();
        assert_eq!((dut.output("x"), dut.output("y")), (Some(1), Some(0)));
        dut.step(&[("b", 1)]).unwrap();
        dut.step(&[("b", 0)]).unwrap();
        assert_eq!(dut.output("y"), Some(1));
        dut.restore_state(&image).unwrap();
    }
}

#[test]
fn command_backend_checks_interface_and_renews_without_resampling() {
    let peer = ReferencePeer::build();
    let dir = std::env::temp_dir().join(format!("veryl-command-{}", std::process::id()));
    std::fs::create_dir(&dir).unwrap();
    let ports = dir.join("sar.ports");
    let harness = dir.join("cosim.sv");
    let result = peer.run(&["--emit-ports", "--top", "Sar11", "sar.veryl"], "");
    assert!(result.status.success(), "{result:?}");
    let interface = String::from_utf8(result.stdout).unwrap();
    assert!(interface.contains("output [10:0] dac"));
    assert!(!interface.contains("always_ff"));
    std::fs::write(&ports, interface).unwrap();
    std::fs::write(dir.join("sar.veryl"), SAR).unwrap();
    // Minimal metadata from the host. Map order differs from declaration order.
    std::fs::write(&harness, r#"module zams_cosim_harness;
        wire adc_strobe = dut.done;
        Sar11 dut(.busy(drives[0:0]), .start(senses[0:0]), .cmp(senses[1:1]), .rst(senses[2:2]), .clk(senses[3:3]));
        stop_tick = 64'd8;
        $display("ZAMS_COSIM_RENEW_V1");
        $strobe("%d %b %b %b", tick, drives, adc_strobe, dut.code);
        endmodule
    "#).unwrap();
    let args = [
        "-s",
        "zams_cosim_harness",
        ports.to_str().unwrap(),
        harness.to_str().unwrap(),
    ];
    let result = peer.run(&args, "0100\n-2\n-5\n8\n1001\n8\n");
    assert!(result.status.success(), "{result:?}");
    assert_eq!(
        String::from_utf8(result.stdout).unwrap(),
        "ZAMS_COSIM_RENEW_V1
ZAMS_COSIM 0
ZAMS_COSIM 0 0 0 00000000000
ZAMS_COSIM 2 RENEW
ZAMS_COSIM 5 RENEW
ZAMS_COSIM 8
ZAMS_COSIM 8 1 0 00000000000
"
    );
    for grant in ["-8", "-9", "-2\n-2"] {
        assert!(!peer
            .run(&args, &format!("0100\n{grant}\n"))
            .status
            .success());
    }
    std::fs::write(&ports, "module Sar11(); endmodule").unwrap();
    let stale = peer.run(&args, "");
    assert!(!stale.status.success());
    assert!(String::from_utf8_lossy(&stale.stderr).contains("stale interface"));
    std::fs::remove_dir_all(dir).unwrap();
}
