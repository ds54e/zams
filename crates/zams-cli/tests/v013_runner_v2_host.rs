//! Offline process tests. The peer uses independent big-endian reference
//! bytes and checks the CLI's exact stream, including LF and the final EOF.
#![cfg(unix)]

#[path = "support/executable.rs"]
mod executable;
#[path = "support/test_dir.rs"]
mod test_dir;

use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};

struct Bench(PathBuf);

const LOGIC: &str = r#"{"schema_version":3,"structure":{"sample_ps":1,"ports":{"a2d":[{"port":"d","node":"vdd"}],"d2a":[{"port":"y","node":"pad"}]}}}"#;

impl Bench {
    fn new(map: &str, script: &str) -> Self {
        let dir = test_dir::create("runner v3");
        fs::write(dir.join("deck.sp"), "boundary\nVdd vdd 0 1\nVin sample 0 0.5\nR1 pad 0 1k\nR2 load 0 1k\n.tran 1p 3p\n.end\n").unwrap();
        fs::write(dir.join("map.json"), map).unwrap();
        fs::write(dir.join("dut.sv"), "module Top; endmodule").unwrap();
        let source = format!(
            r#"#!/usr/bin/env python3
import sys, struct, os
from pathlib import Path
args = sys.argv[1:]
with open("commands", "a") as log:
    print(" ".join(args), file=log)
v3 = "ZAMS_COSIM_RUNNER_V4"
v1 = "ZAMS_COSIM_RUNNER_V1"
if args[0] == "--emit-ports":
    if "VERSION" in os.environ:
        print("//", os.environ["VERSION"])
    print("module Top(input sample, output pad); endmodule")
    sys.exit()
if args == ["--protocol"]:
    print(os.getenv("VERSION",v3))
    sys.exit()
assert args[:2] == ["-s", "Top"]
def send(frame):
    print(v3, frame.hex(), flush=True)
def expect(frame):
    line = sys.stdin.buffer.readline()
    assert line == (v3+" "+frame.hex()+"\n").encode(), (line,frame.hex())
    with open("wire", "ab") as out:
        out.write(line)
def negotiate(flags):
    assert "--stdio" in args
    import hashlib
    ports = []
    for flag,d in [("--a2d","I"),("--d2a","O")]:
        for i,a in enumerate(args):
            if a==flag:
                name,width = args[i+1].split(":")
                field = "R:64" if width=="real" else "N:320" if width=="norton_net" else "L:"+width
                ports.append(":".join([name,d,field,"0"*16]))
    offer = " ".join([v3,"07",args[args.index("--quantum-fs")+1],"0"]+ports)
    print(offer,flush=True)
    digest = hashlib.sha256(offer.encode()).hexdigest()
    assert input() == digest
    print(digest,flush=True)
def packet(tag, tick, *values):
    return tag + struct.pack(">QI",tick,len(values)) + b"".join(values)
def bit(v):
    return b'L' + struct.pack(">IQQ",1,v,0)
{script}
assert not sys.stdin.buffer.read()
"#
        );
        executable::write(&dir.join("peer"), &source).unwrap();
        Self(dir)
    }

    fn command(&self) -> Command {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&self.0).args([
            "cosim",
            "--netlist",
            "deck.sp",
            "--connect",
            "map.json",
            "--sv",
            "dut.sv",
            "--top",
            "Top",
            "--digital-backend",
            "celox",
            "--digital-bin",
            "./peer",
        ]);
        cmd
    }

    fn run(&self, args: &[&str]) -> Output {
        self.command().args(args).output().unwrap()
    }

    fn read(&self, name: &str) -> String {
        fs::read_to_string(self.0.join(name)).unwrap()
    }
}

impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn success(output: Output) {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

fn failure(output: Output, reason: &str) {
    let error = String::from_utf8_lossy(&output.stderr);
    assert!(
        !output.status.success() && error.contains(reason),
        "expected {reason:?}: {error}"
    );
}

#[test]
fn negotiates_v2_and_runs_the_same_public_ticks_on_v1_fallback() {
    let b = Bench::new(
        LOGIC,
        r#"
negotiate(1)
for t in [0,3]:
    expect(packet(b'S', t, bit(1)))
    send(packet(b'D', t, bit(1)))
"#,
    );
    success(b.command().output().unwrap());
    assert!(b.read("commands").starts_with("--protocol\n-s Top --stdio"));
    let baseline = b.read("cosim.events");
    success(b.run(&[]));
    assert_eq!(b.read("cosim.events"), baseline);
    for stale in ["ZAMS_COSIM_RUNNER_V1", "ZAMS_COSIM_RUNNER_V2"] {
        failure(
            b.command().env("VERSION", stale).output().unwrap(),
            "protocol mismatch",
        );
    }
}

#[test]
fn four_state_129_bits_use_low_words_first_and_distinct_x_z_planes() {
    let ports = |prefix: &str, input: bool| {
        [64, 64, 1]
            .into_iter()
            .enumerate()
            .map(|(word, n)| {
                let nodes = (0..n)
                    .map(|bit| {
                        if !input {
                            r#""pad""#
                        } else if bit == word || word == 2 {
                            r#""vdd""#
                        } else {
                            r#""gnd""#
                        }
                    })
                    .collect::<Vec<_>>()
                    .join(",");
                format!(r#"{{"port":"{prefix}{word}","nodes":[{nodes}]}}"#)
            })
            .collect::<Vec<_>>()
            .join(",")
    };
    let map = format!(
        r#"{{"schema_version":3,"structure":{{"sample_ps":1,"ports":{{"a2d":[{}],"d2a":[{}]}}}}}}"#,
        ports("a", true),
        ports("y", false)
    );
    let b = Bench::new(
        &map,
        r#"
negotiate(1)
assert "data:129" in args and "mirror:129" in args
def vector(*planes):
    return b'L'+struct.pack(">I6Q",129,*planes)
for t in range(4):
    data = vector(1,2,1,0,0,0)
    expect(packet(b'S',t,data))
    masked = vector(6,1,0,12,3,1)
    send(packet(b'D',t,data if t == 0 else masked))
"#,
    );
    success(b.run(&[
        "--mode",
        "sampled",
        "--runner-a2d",
        "data:129",
        "--runner-d2a",
        "mirror:129",
    ]));
    let events = b.read("cosim.events");
    let drives: Vec<_> = events
        .lines()
        .filter(|line| line.contains("\td2a\t"))
        .map(|line| line.rsplit_once('\t').unwrap().1)
        .collect();
    assert!(drives.len() >= 129);
    for (i, bit) in drives[..129].iter().enumerate() {
        assert_eq!(*bit, if matches!(i, 0 | 65 | 128) { "1" } else { "0" });
    }
    assert_eq!(&drives[129..], ["0", "1", "x", "z", "x", "z", "z"]);
}

#[test]
fn binary64_replay_preserves_signed_zero_subnormals_max_and_payload_bits() {
    let b = Bench::new(
        r#"{"schema_version":3,"structure":{"sample_ps":1,"ports":{"a2d_real":[{"port":"sample","node":"sample"}],
        "d2a_real":[{"port":"mirror","node":"pad","r_ohm":1e308},
                    {"port":"bits","node":"load","r_ohm":1e308}]}}}"#,
        r#"
negotiate(2)
assert "sample:real" in args and "bits:real" in args
for t,bits in enumerate([0x8000000000000000,1,0x7fefffffffffffff,0xbfd0123456789abc]):
    real = b'R'+struct.pack(">d",0.5)
    expect(packet(b'S',t,real))
    send(packet(b'D',t,real,b'R'+struct.pack(">Q",bits)))
"#,
    );
    let run = |extra: &[&str]| {
        fs::write(b.0.join("wire"), "").unwrap();
        success(
            b.run(
                &[
                    &["--mode", "sampled", "--runner-a2d", "sample:wreal"][..],
                    extra,
                ]
                .concat(),
            ),
        );
        (
            b.read("wire"),
            b.read("cosim.events"),
            fs::read(b.0.join("cosim.zwf")).unwrap(),
        )
    };
    let first = run(&["--save-at", "1ps", "--save-state", "state"]);
    assert_eq!(first, run(&[]));
    assert_eq!(first, run(&["--restart", "state"]));
    let bits: Vec<u64> = first
        .1
        .lines()
        .filter(|line| line.contains("\td2a_real\tbits\t"))
        .map(|line| u64::from_str_radix(line.rsplit_once('\t').unwrap().1, 16).unwrap())
        .collect();
    assert_eq!(
        bits,
        [
            (-0.0f64).to_bits(),
            1,
            f64::MAX.to_bits(),
            0xbfd0123456789abc
        ]
    );
    assert!(first.1.contains("\td2a_real\tmirror\t3fe0000000000000"));
}

#[test]
fn norton_pair_is_one_value_in_both_directions() {
    let b = Bench::new(
        r#"{"schema_version":3,"structure":{"sample_ps":1,"ports":{"a2d_real":[{"port":"g_in","node":"sample"},{"port":"i_in","node":"vdd"}],
    "d2a_real":[{"g_port":"g_out","j_port":"i_out","node":"pad"}]}}}"#,
        r#"
negotiate(4)
assert "g_in,i_in:norton_net" in args and "g_out,i_out:norton_net" in args
for t in range(4):
    pair = b'N'+struct.pack(">5d",0,0,0.5,1.0,0)
    expect(packet(b'S',t,pair))
    send(packet(b'D',t,pair if t == 0 else b'N'+struct.pack(">5d",0,0,0.0,-0.0,0)))
"#,
    );
    success(b.run(&["--mode", "sampled", "--runner-a2d", "g_in,i_in:norton_net"]));
    let events = b.read("cosim.events");
    for word in [
        "g_out\t3fe0000000000000",
        "i_out\t3ff0000000000000",
        "g_out\t0000000000000000",
        "i_out\t8000000000000000",
    ] {
        assert!(events.contains(word), "{events}");
    }
}

#[test]
fn io_udn_exchanges_voltage_and_native_norton_contribution() {
    let b = Bench::new(
        r#"{"schema_version":3,"structure":{"sample_ps":1,"ports":{"io_udn":[{"port":"bias","node":"pad"}]}}}"#,
        r#"
negotiate(6)
assert "bias:real" in args and "bias__g,bias__j:norton_net" in args
for t in range(4):
    expect(packet(b'S',t,b'R'+struct.pack(">d",0.0)))
    send(packet(b'D',t,b'N'+struct.pack(">5d",0,0,0.25,-0.0,0)))
"#,
    );
    success(b.run(&["--mode", "sampled"]));
    let events = b.read("cosim.events");
    assert!(events.contains("bias__g\t3fd0000000000000"), "{events}");
    assert!(events.contains("bias__j\t8000000000000000"), "{events}");
}

#[test]
fn port_discovery_rejects_an_unsupported_runner_banner() {
    let b = Bench::new(
        r#"{"schema_version":3,"structure":{"auto_connect":true,"settings":{"vdd":"vdd"}}}"#,
        "",
    );
    for version in [None, Some("ZAMS_COSIM_RUNNER_V4")] {
        let mut cmd = b.command();
        cmd.env_remove("VERSION");
        if let Some(version) = version {
            cmd.env("VERSION", version);
        }
        success(cmd.arg("--ie-report").output().unwrap());
    }
    failure(
        b.command()
            .arg("--ie-report")
            .env("VERSION", "ZAMS_COSIM_RUNNER_V2")
            .output()
            .unwrap(),
        "protocol mismatch",
    );
}

#[test]
fn connect_map_rejects_unknown_schema_and_runner_version_fields() {
    for (map, reason) in [
        (
            LOGIC.replace("schema_version\":3", "schema_version\":5"),
            "MAP-SCHEMA-V3",
        ),
        (
            LOGIC.replacen('{', r#"{"protocol_version":3,"#, 1),
            "/protocol_version",
        ),
    ] {
        let b = Bench::new(&map, "");
        failure(b.run(&[]), reason);
    }
}

#[test]
fn fails_closed_on_version_capability_framing_and_child_errors() {
    let b = Bench::new(LOGIC, "sys.exit(9)");
    failure(
        b.command()
            .env("VERSION", "ZAMS_COSIM_RUNNER_V2")
            .output()
            .unwrap(),
        "protocol mismatch",
    );
    for (script, reason) in [
        ("print(v1, '4301', flush=True)", "protocol mismatch"),
        ("send(b'C\\x00'); expect(b'R\\x01')", "protocol mismatch"),
        ("sys.exit(9)", "EOF awaiting V4 layout"),
        ("negotiate(1); input(); send(packet(b'D',0,bit(1))); input(); send(packet(b'D',3,bit(1))); sys.stdin.buffer.read(); sys.exit(9)", "exit status: 9"),
        ("send(b'C\\x10')", "protocol mismatch"),
        ("negotiate(1); input(); send(packet(b'D',0,b'R'+bytes(8)))", "type mismatch"),
        ("negotiate(1); input(); send(packet(b'D',0))", "port count mismatch"),
        ("negotiate(1); input(); send(packet(b'D',0,b'L'+struct.pack('>IQQ',2,0,0)))", "width mismatch"),
        ("negotiate(1); input(); sys.exit(7)", "EOF awaiting Drive"),
        ("negotiate(1); input(); send(b'D')", "truncated"),
        (
            "negotiate(1); input(); print(v3,'44',end=''); sys.exit()",
            "missing LF",
        ),
        (
            "negotiate(1); input(); send(packet(b'D',1,bit(1)))",
            "tick mismatch",
        ),
        (
            "negotiate(1); input(); send(packet(b'D',0,bit(2)))",
            "padding",
        ),
        (
            "negotiate(1); input(); send(packet(b'D',0,bit(1))+b'!')",
            "trailing",
        ),
    ] {
        let peer = Bench::new(LOGIC, script);
        failure(peer.run(&[]), reason);
        assert_eq!(peer.0.join("cosim.events").exists(),reason=="exit status: 9","{reason}");
    }
}

// Supply exact boundary words independent of any analog solver rounding.
// Include the CLI codec alone, without building the whole binary test suite.
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
#[path = "../src/cosim/io.rs"]
#[allow(dead_code)] // The unrelated split-pad models also live in this module.
mod boundary;

#[test]
fn v4_ties_follow_live_inputs_without_consuming_a_sense_bit() -> Result<()> {
    use boundary::{Binding::Logic, RunnerV4};
    let mut host = RunnerV4 {
        ties: b"01xz".to_vec(),
        inputs: vec![Logic(4)],
        offer: String::new(),
        adc_indices: None,
        mapped_bits: 0,
        capture_bits: 0,
        outputs: vec![],
        logic_width: 0,
        period: None,
        stop: 1,
        udn: false,
    };
    // Bits 1 and 2 have aval set. Bits 2 and 3 have bval set.
    let field = |width: u32, aval: u64, bval: u64| {
        let mut bytes = vec![b'L'];
        bytes.extend(width.to_be_bytes());
        bytes.extend(aval.to_be_bytes());
        bytes.extend(bval.to_be_bytes());
        bytes
    };
    let mut frame = Vec::new();
    host.sense_values(&mut frame, "0")?;
    assert_eq!(frame, field(4, 6, 12));
    host.inputs.insert(0, Logic(2));
    frame.clear();
    host.sense_values(&mut frame, "10")?;
    assert_eq!(frame, [field(2, 2, 0), field(4, 6, 12)].concat());
    assert!(host.sense_values(&mut Vec::new(), "1").is_err());
    Ok(())
}

#[test]
fn typed_round_trip_preserves_every_bit_in_both_directions() -> Result<()> {
    use boundary::{Binding::*, RunnerV4};
    let ports = vec![Logic(129), Real, Norton];
    let host = RunnerV4 {
        ties: Vec::new(),
        inputs: ports.clone(),
        offer: "ZAMS_COSIM_RUNNER_V4 07 1000 0".into(),
        adc_indices: None,
        mapped_bits: 129,
        capture_bits: 129,
        outputs: ports,
        logic_width: 129,
        period: None,
        stop: u64::MAX,
        udn: false,
    };
    let mut request = Vec::new();
    use zams_cli::pdk_install::{hex, sha256_bytes};
    let digest = hex(&sha256_bytes(host.offer.as_bytes()));
    host.negotiate(
        &mut format!("{}\n{digest}\n", host.offer).as_bytes(),
        &mut request,
    )?;
    assert_eq!(request, format!("{digest}\n").as_bytes());
    let logic = format!("zxz{}1x0z", "0".repeat(122));
    let mut arbitrary = 0x913d_04e2_7af1_3456u64;
    let values = [
        0,
        (-0.0f64).to_bits(),
        1,
        0x8000000000000001,
        f64::MAX.to_bits(),
        f64::MIN.to_bits(),
    ]
    .into_iter()
    .chain(
        (0..256)
            .map(|_| {
                arbitrary = arbitrary.wrapping_mul(6364136223846793005).wrapping_add(1);
                arbitrary
            })
            .filter(|bits| f64::from_bits(*bits).is_finite()),
    );
    for bits in values {
        let reply = format!("{logic} {bits:016x} 3fd0000000000000 {bits:016x}");
        let mut frame = Vec::new();
        host.sense(&mut frame, u64::MAX, &reply)?;
        // Low word ends in 1X0Z, middle word starts with XZ, bit 128 is Z.
        let payload = format!(
            concat!(
                "ffffffffffffffff00000003",
                "4c00000081",
                "000000000000000c80000000000000000000000000000000",
                "0000000000000005c0000000000000000000000000000001",
                "52{0:016x}4e000000000000000000000000000000003fd0000000000000{0:016x}0000000000000000\n"
            ),
            bits
        );
        assert_eq!(
            frame,
            format!("ZAMS_COSIM_RUNNER_V4 53{payload}").as_bytes()
        );
        let drive = format!("ZAMS_COSIM_RUNNER_V4 44{payload}");
        assert_eq!(
            host.drive_frame(&mut drive.as_bytes(), u64::MAX, &[])?,
            format!("ZAMS_COSIM {} {reply}\n", u64::MAX)
        );
    }
    for (real, g) in [(f64::INFINITY, 0.), (f64::NAN, 1.), (1., -0.25f64)] {
        let mut sent = Vec::new();
        let invalid = format!(
            "{logic} {:016x} {:016x} 0000000000000000",
            real.to_bits(),
            g.to_bits()
        );
        assert!(host.sense(&mut sent, 0, &invalid).is_err());
        assert!(sent.is_empty());
    }
    Ok(())
}
