//! Exercise the same public Sense/Drive exchange with real HDL peers.
#[path = "support/ckp4.rs"]
mod ckp4;
#[cfg(unix)]
#[path = "support/executable.rs"]
mod executable;
#[cfg(unix)]
#[allow(dead_code)]
#[path = "../src/cosim/layout.rs"]
mod layout;
use wave_a::result;
#[path = "cosim/verilator.rs"]
mod verilator;
#[path = "support/wave_a.rs"]
mod wave_a;
#[path = "support/xezim.rs"]
mod xezim;

fn xezim_program() -> Option<&'static std::path::Path> {
    static BIN: std::sync::OnceLock<Option<std::path::PathBuf>> = std::sync::OnceLock::new();
    BIN.get_or_init(xezim::binary).as_deref()
}

fn installed(program: &str) -> bool {
    if program == "xezim" {
        xezim_program().is_some()
    } else {
        wave_a::installed(program)
    }
}

use wave_a::{
    json::{self, Json},
    Bench,
};

const DECK: &str = r#"Power FSM
.param cosim_power_vdd__v_off=0.4 cosim_power_vdd__v_on=0.8 cosim_power_vdd__v_rec=0.65
.param cosim_power_vdd__por_rst_n=-1 cosim_power_vdd__max_brownouts=1
Vdd vdd 0 pwl(0 0 1p 0 1.8p 1 4p 1 4.8p 0 6p 0 6.8p 1 10p 1)
R1 out 0 1k
.tran 1p 10p
.end
"#;

const MAP: &str = r#"{"schema_version":4,"power_domains":[{"rail":"vdd"}],"structure":{
"settings":{"vdd":1},"sample_ps":1,"ports":{
"a2d":[{"port":"good","node":"vdd","ref_node":"0","vdiff_low":0.4,"vdiff_high":0.8}],
"d2a":[{"port":"rst_n","node":"out"}]},"snapshots":[{"t":5e-12,"probes":["vdd"]}]}}"#;

const DUT: &str = "`timescale 1ps/1fs
module dut(input good, output rst_n);
assign rst_n = good;
endmodule
";

fn bench() -> Bench {
    let b = Bench::new();
    b.put("d.sp", DECK);
    b.put("dut.sv", DUT);
    b.put("map.json", MAP);
    b
}

fn check<'a>(doc: &'a Json, kind: &str) -> &'a Json {
    doc["checks"]
        .array()
        .iter()
        .find(|c| c["kind"].string() == kind)
        .unwrap_or_else(|| panic!("missing check {kind}: {doc:?}"))
}

fn run(b: &Bench, backend: &str, flags: &[&str], code: i32) -> String {
    let peer = match backend {
        "xezim" => vec![
            "dut.sv",
            "--digital-backend",
            "xezim",
            "--digital-bin",
            xezim_program().unwrap().to_str().unwrap(),
        ],
        "ghdl" | "nvc" => vec![
            "--sv",
            "peer.vhd",
            "--digital-backend",
            "cmd",
            "--digital-bin",
            "./runner",
        ],
        _ => vec!["dut.sv", "--digital-backend", backend],
    };
    let args = [
        &[
            "cosim",
            "d.sp",
            "--top",
            "dut",
            "--connect",
            "map.json",
            "--json",
        ][..],
        &peer,
        flags,
    ]
    .concat();
    let result = if backend == "verilator" {
        let mut cmd = std::process::Command::new(env!("CARGO_BIN_EXE_zams"));
        verilator::configure(&mut cmd);
        let result = cmd.current_dir(&b.0).args(&args).output().unwrap();
        assert_eq!(result.status.code(), Some(code), "{result:?}");
        result
    } else {
        b.run(&args, code)
    };
    String::from_utf8(result.stdout).unwrap()
}

fn deterministic(b: &Bench, backend: &str, flags: &[&str], code: i32) -> Json {
    let trial = |threads| run(b, backend, &[flags, &["--threads", threads]].concat(), code);
    let cold = trial("1");
    let parallel = trial("4");
    // Compare the full JSON, including all physical times and both hashes.
    assert!(cold.contains("\"threads\":1"));
    assert!(parallel.contains("\"threads\":4"));
    assert_eq!(cold, result::serial_provenance(&parallel));
    json::parse(&cold)
}

#[cfg(unix)]
fn vhdl(b: &Bench, backend: &str, drive: &str) {
    use zams_cli::pdk_install::{hex, sha256_bytes};
    let offer = layout::offer(1000, false, &["good:1".into()], &["rst_n:1".into()]);
    let digest = hex(&sha256_bytes(offer.as_bytes()));
    let source = include_str!("cosim/power_peer.vhd")
        .replace("@VERSION@", layout::VERSION)
        .replace("@DRIVE@", drive)
        .replace("@OFFER@", &offer)
        .replace("@DIGEST@", &digest);
    b.put("peer.vhd", &source);
    let commands = match backend {
        "ghdl" => "ghdl -a --std=08 peer.vhd\nghdl -e --std=08 peer\nexec ghdl -r --std=08 peer",
        "nvc" => "nvc --std=2008 -a peer.vhd -e peer\nexec nvc --std=2008 -r peer",
        _ => unreachable!(),
    };
    executable::write(
        &b.0.join("runner"),
        &format!(
            r#"#!/bin/sh
set -eu
if [ "$1" = "--protocol" ]; then echo {}; exit 0; fi
cd "$(dirname "$0")"
{commands}
"#,
            layout::VERSION
        ),
    )
    .unwrap();
}

fn parity(backend: &str, program: &str) {
    let available = if backend == "verilator" {
        verilator::available()
    } else {
        installed(program)
    };
    if !available {
        eprintln!("Skipping {backend}: {program} unavailable");
        return;
    }
    let b = bench();
    #[cfg(unix)]
    if matches!(backend, "nvc" | "ghdl") {
        vhdl(&b, backend, "good");
    }
    let doc = deterministic(&b, backend, &["--mode", "sampled", "--no-wave"], 0);
    if backend != "icarus" && installed("iverilog") {
        let reference = sampled(&b, &["--threads", "1", "--no-wave"], 0);
        for key in ["committed_trajectory_hash", "event_log_hash"] {
            assert_eq!(
                doc["summary"][key].string(),
                reference["summary"][key].string(),
                "{backend}"
            );
        }
        assert_eq!(
            format!("{:?}", doc["checks"]),
            format!("{:?}", reference["checks"])
        );
    }
    assert_eq!(doc["status"].string(), "PASS");
    let state = check(&doc, "power_state");
    assert_eq!(state["object"].string(), "ON");
    assert_eq!(state["t_s"].number(), 7e-12);
    assert_eq!(state["reason"].string(), "expect ON, 11 samples");
    let brown = check(&doc, "brownout");
    assert_eq!(brown["value"].number(), 1.);
    assert_eq!(brown["t_s"].number(), 5e-12);
    let reset = check(&doc, "power_reset");
    assert_eq!(reset["value"].number(), 2.);
    assert_eq!(reset["t_s"].number(), 7e-12);
    assert_eq!(
        doc["runs"].array()[0]["results"]["v(vdd)@5e-12"].number(),
        0.
    );

    // Force a binding violation on the same circuit in event mode. Neither
    // the pass nor the sticky failure may depend on the peer or thread count.
    let doc = deterministic(
        &b,
        backend,
        &[
            "--mode",
            "event",
            "--no-wave",
            "--set",
            "cosim_power_vdd__max_brownouts=0",
        ],
        1,
    );
    let brown = check(&doc, "brownout");
    assert_eq!(brown["status"].string(), "FAIL");
    assert_eq!(brown["t_s"].number(), 5e-12);
    assert_eq!(check(&doc, "power_reset")["status"].string(), "PASS");
    assert_eq!(check(&doc, "power_state")["object"].string(), "ON");

    // Start powered so the first bad reset can only be due to the dip.
    // Check both a missed assertion and loss of evidence at that boundary.
    b.put("d.sp", &DECK.replace("0 0 1p 0", "0 1 1p 1"));
    for (level, code, status) in [("1", 1, "FAIL"), ("x", 5, "INCONCLUSIVE")] {
        let unknown = level == "x";
        match backend {
            #[cfg(unix)]
            "ghdl" | "nvc" => vhdl(
                &b,
                backend,
                if unknown {
                    "'1' when good = '1' else 'X'"
                } else {
                    "'1'"
                },
            ),
            _ => {
                let drive = match backend {
                    "verilator" if unknown => "1'b1; assign zams_dpi::drive_bval = ~good",
                    _ if unknown => "good ? 1'b1 : 1'bx",
                    _ => "1'b1",
                };
                b.put("dut.sv", &DUT.replace("= good;", &format!("= {drive};")));
            }
        }
        let doc = deterministic(&b, backend, &["--mode", "event", "--no-wave"], code);
        let reset = check(&doc, "power_reset");
        assert_eq!(reset["status"].string(), status);
        assert_eq!(
            reset["reason"].string(),
            format!("rst_n={level} expected 0 at 5000 fs")
        );
        assert_eq!(check(&doc, "power_state")["object"].string(), "ON");
    }
}

#[test]
fn icarus_power() {
    parity("icarus", "iverilog");
}
#[test]
fn xezim_power() {
    parity("xezim", "xezim");
}
#[test]
fn verilator_power() {
    parity("verilator", "verilator");
}
#[cfg(unix)]
#[test]
fn ghdl_power() {
    parity("ghdl", "ghdl");
}
#[cfg(unix)]
#[test]
fn nvc_power() {
    parity("nvc", "nvc");
}

fn sampled(b: &Bench, flags: &[&str], code: i32) -> Json {
    let args = [&["--mode", "sampled"][..], flags].concat();
    json::parse(&run(b, "icarus", &args, code))
}

#[test]
fn two_stage_por_matches_power_fsm_replay_and_catches_early_release() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    b.put(
        "d.sp",
        "Sequenced resets
.param cosim_power_dd__v_off=0.4 cosim_power_dd__v_on=0.8 cosim_power_dd__v_rec=0.65
.param cosim_power_dd__ramp_fs=2000 cosim_power_dd__t_min_dwell_fs=3000
.param cosim_power_dd__por_rst_n=-1 cosim_power_dd__por_rst=2
Vs dd 0 PWL(0 0 0.9p 1 5p 1 5.9p 0 7p 0 7.9p 1 12p 1)
.tran 1p 12p
.end
",
    );
    b.put("dut.sv", "module dut(input rst, rst_n); endmodule\n");
    b.put(
        "map.json",
        r#"{"schema_version":4,"power_domains":[{"rail":"dd"}],
        "structure":{"ports":{"host":[{"port":"rst","width":1,"init":"1"},
                                     {"port":"rst_n","width":1,"init":"0"}]}}}"#,
    );
    let stimulus =
        "#zams.dtl/1 tick_fs=1000\n4 rst_n 1\n5 rst 0\n6 rst 1\n6 rst_n 0\n10 rst_n 1\n11 rst 0\n";
    b.put("por.dtl", stimulus);
    let args = ["--branch-stim", "por.dtl", "--no-wave"];
    let doc = sampled(&b, &args, 0);
    let resets: Vec<_> = doc["checks"]
        .array()
        .iter()
        .filter(|c| c["kind"].string() == "power_reset")
        .map(|c| (c["name"].string(), c["value"].number(), c["t_s"].number()))
        .collect();
    assert_eq!(resets, [("rst", 2., 11e-12), ("rst_n", 2., 10e-12)]);
    assert_eq!(check(&doc, "brownout")["t_s"].number(), 6e-12);
    b.put(
        "fsm.json",
        r#"{"schema":"zams.power_fsm/1",
        "domains":[{"name":"dd","v_off":0.4,"v_rec":0.65,"v_on":0.8,"ramp_fs":2000,
        "t_min_dwell_fs":3000,"por_release":["rst_n","rst"],"expect":"ON"}],
        "samples":[[0,0],[1000,1],[2000,1],[3000,1],[4000,1],[5000,1],[6000,0],
                   [7000,0],[8000,1],[9000,1],[10000,1],[11000,1],[12000,1]]}"#,
    );
    let replay = b.run(&["study", "power-fsm", "fsm.json", "--json"], 0);
    let oracle = json::parse(std::str::from_utf8(&replay.stdout).unwrap());
    let state = check(&doc, "power_state");
    let reference = check(&oracle, "power_state");
    assert_eq!(state["value"].number(), reference["value"].number());
    assert_eq!(state["t_s"].number(), reference["t_s"].number());

    b.put("por.dtl", &stimulus.replace("10 rst_n", "9 rst_n"));
    let doc = sampled(&b, &args, 1);
    let bad = doc["checks"]
        .array()
        .iter()
        .find(|c| c["status"].string() == "FAIL")
        .unwrap();
    assert_eq!(bad["reason"].string(), "rst_n=1 expected 0 at 9000 fs");
}

#[test]
fn passive_across_event_rollback_and_sub_ps_clocks() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    let plain = DECK
        .lines()
        .filter(|l| !l.starts_with(".param"))
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    for args in [
        &["--mode", "event"][..],
        &["--mode", "sampled", "--tick", "100fs", "--no-wave"],
        #[cfg(unix)]
        &[
            "--mode",
            "sampled",
            "--tick",
            "1fs",
            "--sync",
            "vpi",
            "--no-wave",
        ],
    ] {
        b.put("d.sp", &plain);
        let reference = json::parse(&run(&b, "icarus", args, 0));
        assert!(reference["checks"].array().is_empty());
        b.put("d.sp", DECK);
        let observed = json::parse(&run(&b, "icarus", args, 0));
        if args[1] == "event" {
            assert!(observed["summary"]["rollback_count"].number() > 0.);
            assert_eq!(observed["summary"]["ipc_exchanges"].number(), 5.);
            assert_eq!(
                check(&observed, "power_state")["reason"].string(),
                "expect ON, 5 samples"
            );
        }
        for hash in [
            "committed_trajectory_hash",
            "event_log_hash",
            "observe_sha256",
            "structure_sha256",
        ] {
            assert_eq!(
                observed["summary"][hash].string(),
                reference["summary"][hash].string()
            );
        }
        assert_eq!(check(&observed, "brownout")["t_s"].number(), 5e-12);
        assert_eq!(check(&observed, "power_reset")["t_s"].number(), 7e-12);
    }
}

#[test]
fn settings_match_whole_local_rail_and_reset_names() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    let deck = DECK
        .replace("vdd", "vdd__core")
        .replace("rst_n", "rst__n")
        .replace("R1 out", "Vother vdd 0 1\nR1 out");
    let map = MAP
        .replace(r#""vdd""#, r#""VDD__core""#)
        .replace(r#""VDD__core":1"#, r#""vdd":1"#)
        .replace(
            r#""rail":"VDD__core""#,
            r#""rail":"vdd"},{"rail":"VDD__core""#,
        )
        .replace("rst_n", "rst__n");
    b.put("d.sp", &deck);
    b.put("map.json", &map);
    b.put("dut.sv", &DUT.replace("rst_n", "rst__n"));
    let doc = sampled(&b, &[], 0);
    assert_eq!(doc["checks"].array().len(), 3);
    assert_eq!(check(&doc, "brownout")["name"].string(), "VDD__core");
    assert_eq!(check(&doc, "power_reset")["name"].string(), "rst__n");
}

#[test]
fn snapshots_use_held_bits_and_count_each_instant_once() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    let map = MAP.replace("\"sample_ps\":1", "\"sample_ps\":2").replace(
        r#"{"t":5e-12,"probes":["vdd"]}"#,
        r#"{"t":4.95e-12,"probes":["vdd","v(vdd,0)"]},{"t":6e-12,"probes":["vdd"]}"#,
    );
    b.put("map.json", &map);
    let doc = sampled(&b, &["--save-at", "6ps", "--save-state", "prefix"], 1);
    assert_eq!(
        check(&doc, "power_state")["reason"].string(),
        "expect ON, 7 samples"
    );
    assert_eq!(check(&doc, "brownout")["t_s"].number(), 4.95e-12);
    let fault = check(&doc, "power_reset");
    assert_eq!(fault["t_s"].number(), 4.95e-12);
    assert_eq!(fault["reason"].string(), "rst_n=1 expected 0 at 4950 fs");
    let replay = sampled(&b, &["--restart", "prefix", "--no-wave"], 1);
    assert_eq!(
        format!("{:?}", doc["checks"]),
        format!("{:?}", replay["checks"])
    );
    b.put("map.json", &map.replace("4.95e-12", "4.9501e-12"));
    assert!(run(&b, "icarus", &[], 3).contains("whole femtoseconds"));
}

#[test]
fn a_rail_can_be_the_only_measurement_without_adding_exchanges() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    let map = r#"{"schema_version":4,"power_domains":[{"rail":"vdd"}],"structure":{"ports":{}}}"#;
    b.put("dut.sv", "module dut; endmodule\n");
    b.put("map.json", map);
    b.put("d.sp", &DECK.replace("cosim_power_vdd__por_rst_n=-1", ""));
    let doc = sampled(&b, &["--no-wave"], 0);
    assert_eq!(check(&doc, "brownout")["value"].number(), 1.);
    assert_eq!(
        check(&doc, "power_state")["reason"].string(),
        "expect ON, 11 samples"
    );

    b.put(
        "map.json",
        &map.replace(
            r#""ports":{}"#,
            r#""ports":{},"snapshots":[{"t":2e-12,"probes":["vdd"]},
              {"t":5e-12,"probes":["vdd"]},{"t":7e-12,"probes":["vdd"]}]"#,
        ),
    );
    let doc = deterministic(&b, "icarus", &["--mode", "event", "--no-wave"], 0);
    assert_eq!(doc["summary"]["ipc_exchanges"].number(), 2.);
    assert_eq!(check(&doc, "brownout")["t_s"].number(), 5e-12);
    assert_eq!(check(&doc, "power_state")["t_s"].number(), 7e-12);
    assert_eq!(
        check(&doc, "power_state")["reason"].string(),
        "expect ON, 5 samples"
    );

    // A bare declaration still protects its supply without enabling checks.
    let deck = DECK
        .lines()
        .filter(|s| !s.starts_with(".param"))
        .collect::<Vec<_>>()
        .join("\n");
    b.put(
        "d.sp",
        &deck.replace("Vdd ", ".param cosim_power_budget=1\nVdd "),
    );
    assert!(sampled(&b, &["--no-wave"], 0)["checks"].array().is_empty());
    b.put("map.json", map);
    let out = run(&b, "icarus", &["--no-wave"], 3);
    assert!(out.contains("at least one mapped port or measurement"));
}

#[test]
fn terminal_states_distinguish_failed_power_from_an_unfinished_ramp() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    let down = DECK.replace("6.8p 1 10p 1", "6.8p 0 10p 0");
    let off = down.replace("1.8p 1 4p 1", "1.8p 0 4p 0");
    let ramp = DECK
        .replace("4.8p 0 6p 0", "4.8p 1 6p 1")
        .replace("__por_rst_n=-1", "__ramp_fs=6000");
    for (deck, label, since, code) in [
        (off, "OFF", 0., 1),
        (down, "BROWNOUT", 5e-12, 1),
        (ramp, "RAMP", 8e-12, 5),
    ] {
        b.put("d.sp", &deck);
        let doc = deterministic(&b, "icarus", &["--mode", "sampled", "--no-wave"], code);
        let state = check(&doc, "power_state");
        assert_eq!(state["object"].string(), label);
        assert_eq!(state["t_s"].number(), since);
        assert_eq!(state["status"].string(), doc["status"].string());
    }
}

#[test]
fn brownout_limit_and_report_only_preserve_the_first_witness() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    let flags = ["--set", "cosim_power_vdd__max_brownouts=0"];
    let failure = sampled(&b, &flags, 1);
    assert_eq!(check(&failure, "brownout")["t_s"].number(), 5e-12);
    assert_eq!(check(&failure, "power_state")["object"].string(), "ON");
    b.put(
        "map.json",
        &MAP.replace(
            r#""structure":"#,
            r#""report":{"report_only":true},"structure":"#,
        ),
    );
    let doc = sampled(&b, &flags, 0);
    assert!(matches!(check(&doc, "brownout")["binding"], Json::False));
    assert_eq!(check(&doc, "brownout")["status"].string(), "FAIL");
}

#[test]
fn sweep_rebinds_limits_and_resets_history_at_each_corner() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    b.put(
        "d.sp",
        &DECK.replace(
            "Vdd ",
            ".step param cosim_power_vdd__max_brownouts list 0 1\nVdd ",
        ),
    );
    let doc = deterministic(&b, "icarus", &["--sweep", "--mode", "sampled"], 1);
    let counts: Vec<_> = doc["checks"]
        .array()
        .iter()
        .filter(|c| c["kind"].string() == "brownout")
        .map(|c| {
            (
                c["point"].number(),
                c["value"].number(),
                c["max"].number(),
                c["status"].string(),
            )
        })
        .collect();
    assert_eq!(counts, [(0., 1., 0., "FAIL"), (1., 1., 1., "PASS")]);
}

#[test]
fn checkpoint_replays_dwell_and_prior_reset_faults() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    b.put(
        "dut.sv",
        &DUT.replace(
            "assign rst_n = good;",
            "reg latched=0; always @(posedge good) latched=1; assign rst_n=latched;",
        ),
    );
    b.put(
        "d.sp",
        &DECK.replace("Vdd ", ".param cosim_power_vdd__t_min_dwell_fs=3000\nVdd "),
    );
    let first = sampled(&b, &["--save-at", "6ps", "--save-state", "prefix"], 1);
    let fault = check(&first, "power_reset");
    assert_eq!(fault["reason"].string(), "rst_n=1 expected 0 at 5000 fs");
    assert_eq!(check(&first, "power_state")["t_s"].number(), 8e-12);
    let restored = sampled(&b, &["--restart", "prefix", "--no-wave"], 1);
    assert_eq!(
        format!("{:?}", first["checks"]),
        format!("{:?}", restored["checks"])
    );
    sampled(
        &b,
        &[
            "--restart",
            "prefix",
            "--save-at",
            "8ps",
            "--save-state",
            "later",
        ],
        1,
    );
    let chained = sampled(&b, &["--restart", "later", "--no-wave"], 1);
    assert_eq!(
        format!("{:?}", first["checks"]),
        format!("{:?}", chained["checks"])
    );
    sampled(
        &b,
        &[
            "--restart",
            "prefix",
            "--set",
            "cosim_power_vdd__max_brownouts=0",
        ],
        3,
    );
    b.put("dut.sv", DUT);
    b.put("d.sp", DECK);
    let flags = [
        "--incremental",
        "--verify-cold",
        "--no-wave",
        "--prefix-time",
        "6e-12",
    ];
    sampled(&b, &flags, 0);
    let warm = sampled(&b, &flags, 0);
    assert_eq!(check(&warm, "power_reset")["value"].number(), 2.);
}

#[test]
fn power_checkpoint_preserves_a_dip_across_sv_peers() {
    let peers: Vec<_> = [
        ("icarus", installed("iverilog")),
        ("xezim", installed("xezim")),
        ("verilator", verilator::available()),
    ]
    .into_iter()
    .filter_map(|(peer, present)| present.then_some(peer))
    .collect();
    let b = bench();
    b.put("d.sp", &DECK.replace("max_brownouts=1", "max_brownouts=0"));
    let mut reference = None;
    for (i, &writer) in peers.iter().enumerate() {
        let image = format!("{writer}.ckpt");
        let args = ["--mode", "sampled", "--threads", "1"];
        let save = [
            "--wave-out",
            &format!("{writer}.zwf"),
            "--event-log",
            &format!("{writer}.events"),
            "--save-at",
            "6ps",
            "--save-state",
            &image,
        ];
        let cold = json::parse(&run(&b, writer, &[&args[..], &save].concat(), 1));
        let bytes = b.read(&image);
        let (common, digest) = ckp4::common(&bytes, writer);
        assert_eq!(cold["summary"]["branch"]["peer_sha256"].string(), digest);
        if let Some(expected) = &reference {
            assert!(&common == expected, "{writer} power checkpoint differs");
        } else {
            reference = Some(common);
        }
        let reader = peers[(i + 1) % peers.len()];
        let restore = ["--restart", &image, "--no-wave"];
        let warm = json::parse(&run(&b, reader, &[&args[..], &restore].concat(), 1));
        assert_eq!(check(&warm, "brownout")["t_s"].number(), 5e-12);
        assert_eq!(check(&warm, "power_reset")["value"].number(), 2.);
        assert_eq!(
            format!("{:?}", cold["checks"]),
            format!("{:?}", warm["checks"])
        );
        for key in ["committed_trajectory_hash", "event_log_hash"] {
            assert_eq!(cold["summary"][key].string(), warm["summary"][key].string());
        }
    }
}

#[test]
fn held_drive_refreshes_reset_receivers_but_keeps_dut_outputs() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    let restore = ["--restart", "before", "--held-drive", "--no-wave"];
    b.put("d.sp", &DECK.replace("__por_rst_n", "__por_good"));
    let live = sampled(&b, &["--save-at", "3ps", "--save-state", "before"], 0);
    let held = sampled(&b, &restore, 0);
    assert_eq!(
        format!("{:?}", live["checks"]),
        format!("{:?}", held["checks"])
    );

    let b = bench();
    sampled(&b, &["--save-at", "3ps", "--save-state", "before"], 0);
    let held = sampled(&b, &restore, 1);
    assert_eq!(
        check(&held, "power_reset")["reason"].string(),
        "rst_n=1 expected 0 at 5000 fs"
    );
}

#[test]
fn unknown_reset_never_counts_as_an_assertion() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    for level in ["1'bx", "1'bz"] {
        b.put("dut.sv", &DUT.replace("= good;", &format!("= {level};")));
        let doc = sampled(&b, &[], 5);
        assert_eq!(
            check(&doc, "power_reset")["status"].string(),
            "INCONCLUSIVE"
        );
    }
}

#[test]
fn invalid_or_undeclared_rail_settings_fail_before_publication() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    for (from, to, reason) in [
        ("v_rec=0.65", "v_rec=0.9", "INVALID_RECOVERY_VOLTAGE"),
        ("v_on=0.8", "v_on=0.4", "INVALID_HYSTERESIS"),
        ("cosim_power_vdd__v_off=0.4", "", "requires v_off"),
        (
            "max_brownouts=1",
            "ramp_fs=0.5",
            "nonnegative exact integer",
        ),
        ("por_rst_n", "por_missing", "missing or ambiguous"),
        ("power_vdd__", "power_unknown__", "missing MAP v4"),
    ] {
        b.put("d.sp", &DECK.replace(from, to));
        let out = run(&b, "icarus", &[], 3);
        assert!(out.contains(reason), "{out}");
        assert!(!b.0.join("cosim.zwf").exists());
    }
    b.put("d.sp", DECK);
    b.put(
        "map.json",
        &MAP.replace(r#""power_domains":[{"rail":"vdd"}],"#, ""),
    );
    assert!(run(&b, "icarus", &[], 3).contains("missing MAP v4"));
}

// A self-contained, power-aware standard-cell model. No external PDK required.
const GATES: &str = r#"`timescale 1ps/1fs
module sky130_fd_sc_hd__buf_1(input wire A, inout wire VPWR, VGND, VPB, VNB, output wire X);
  assign X = A & VPWR & VPB & ~VGND & ~VNB;
endmodule
module dut(input wire VPWR, VGND, VPB, VNB, output wire rst_n, power_canary);
  sky130_fd_sc_hd__buf_1 gate(.A(1'b1),.VPWR(VPWR),.VGND(VGND),.VPB(VPB),.VNB(VNB),.X(power_canary));
  assign rst_n = power_canary;
endmodule
"#;
const PINS: &str = r#"{"schema_version":4,"power_domains":[{"rail":"vdd"}],"structure":{
"settings":{"vdd":1},"sample_ps":1,"ports":{
"a2d":[{"port":"VPWR","node":"vdd"},{"port":"VGND","node":"0"},
{"port":"VPB","node":"VDD"},{"port":"VNB","node":"0"}],
"d2a":[{"port":"rst_n","node":"out"},{"port":"power_canary","node":"report"}]}}}"#;

fn gates() -> Bench {
    let b = bench();
    b.put(
        "d.sp",
        &DECK.replace(
            "Vdd ",
            ".param cosim_power_vdd__sky130=1\nR2 report 0 1k\nEcopy fake 0 vdd 0 1\nVdd ",
        ),
    );
    b.put("dut.sv", GATES);
    b.put("map.json", PINS);
    b
}

#[test]
fn sky130_needs_proven_pin_identity_on_map_and_all_cells() {
    if !installed("iverilog") {
        return;
    }
    let b = gates();
    let good = deterministic(&b, "icarus", &["--mode", "sampled"], 0);
    assert_eq!(check(&good, "sky130_power_pins")["status"].string(), "PASS");
    for (pin, rail) in [("VPWR", "vdd"), ("VGND", "0"), ("VPB", "VDD"), ("VNB", "0")] {
        let text = format!(r#""{pin}","node":"{rail}""#);
        b.put(
            "map.json",
            &PINS.replace(&text, &text.replace(rail, "fake")),
        );
        let error = run(&b, "icarus", &[], 3);
        assert!(error.contains(&format!("SKY130 {pin}")), "{error}");
        b.put("map.json", PINS);
        b.put(
            "dut.sv",
            &GATES.replace(
                &format!(".{pin}({pin})"),
                &format!(".{pin}({})", if pin == "VPWR" { "VGND" } else { "VPWR" }),
            ),
        );
        assert!(run(&b, "icarus", &[], 3).contains("SKY130"));
        b.put("dut.sv", GATES);
    }
    for (from, to) in [
        (".VPB(VPB),", ""),
        (".A(1'b1)", ".A(VPWR)"),
        (".VNB(VNB)", ".VNB(VPWR)"),
        (".X(power_canary)", ".X(unrelated)"),
        (
            "assign rst_n",
            "sky130_fd_sc_hd__buf_1 bad(.A(VPWR),.X(spare)); assign rst_n",
        ),
    ] {
        b.put("dut.sv", &GATES.replace(from, to));
        let out = run(&b, "icarus", &[], 3);
        assert!(out.contains("SKY130"), "{out}");
    }
}

#[test]
#[cfg(unix)]
fn sky130_event_checks_follow_the_first_visible_femtosecond() {
    let flags = [
        "--mode",
        "event",
        "--tick",
        "1fs",
        "--sync",
        "vpi",
        "--no-wave",
    ];
    for (backend, program) in [("icarus", "iverilog"), ("xezim", "xezim")] {
        if !installed(program) {
            continue;
        }
        let b = gates();
        // The default comparator releases reset before the supply reaches
        // v_on. A coarse sample clock would skip this violation.
        let early = json::parse(&run(&b, backend, &flags, 1));
        assert_eq!(check(&early, "power_reset")["t_s"].number(), 1.534e-12);
        assert_eq!(
            check(&early, "sky130_power_pins")["status"].string(),
            "FAIL"
        );
        let map = PINS.replace("VDD", "vdd").replace(
            r#""node":"vdd""#,
            r#""node":"vdd","ref_node":"0","vdiff_low":0.3895,"vdiff_high":0.8105"#,
        );
        b.put("map.json", &map);
        let doc = deterministic(&b, backend, &flags, 0);
        // Crossings at 4488.4 fs and 6648.4 fs are visible one tick later.
        assert_eq!(check(&doc, "brownout")["t_s"].number(), 4.489e-12);
        assert_eq!(check(&doc, "power_reset")["t_s"].number(), 6.649e-12);
        assert_eq!(check(&doc, "sky130_power_pins")["status"].string(), "PASS");
    }
}

#[test]
fn sky130_body_and_comparator_returns_follow_the_domain_above_ground() {
    if !installed("iverilog") {
        return;
    }
    let b = gates();
    let deck = String::from_utf8(b.read("d.sp")).unwrap();
    b.put(
        "d.sp",
        &deck.replace("Vdd vdd 0", "Vref ret 0 0.5\nVdd vdd ret"),
    );
    let map = PINS
        .replace(
            r#""settings":{"vdd":1}"#,
            r#""settings":{"vdd":1,"vss":"ret"},"domains":{"core":{"vdd":"vdd","vss":"ret"}}"#,
        )
        .replace(r#""node":"0""#, r#""node":"ret""#);
    b.put("map.json", &map);
    let doc = sampled(&b, &["--no-wave"], 0);
    assert_eq!(check(&doc, "sky130_power_pins")["status"].string(), "PASS");
    assert_eq!(check(&doc, "brownout")["t_s"].number(), 5e-12);
    for (bad, reason) in [
        (
            map.replace(r#""VNB","node":"ret""#, r#""VNB","node":"0""#),
            "SKY130 VNB",
        ),
        (
            map.replacen(r#""vss":"ret""#, r#""vss":"0""#, 1),
            "VPWR must sense against the rail return",
        ),
    ] {
        b.put("map.json", &bad);
        assert!(run(&b, "icarus", &[], 3).contains(reason));
    }
}

#[test]
fn sky130_rejects_masked_canaries_and_shadow_supplies() {
    if !installed("iverilog") {
        return;
    }
    let b = gates();
    // All of these designs give the expected wire trace. None proves the
    // connection between that trace and the cell terminals.
    for design in [
        GATES
            .replace("A & VPWR & VPB & ~VGND & ~VNB", "1'bz")
            .replace("assign rst_n", "assign power_canary = VPWR; assign rst_n"),
        GATES.replace(
            "dut(input wire VPWR, VGND, VPB, VNB, output wire rst_n, power_canary);",
            "dut(VPWR, VGND, .VPB(shadow), VNB, rst_n, power_canary);
             input VPWR, VGND, shadow, VNB; output rst_n, power_canary; wire VPB = VPWR;",
        ),
        GATES.replace("dut(input wire VPWR", "dut(input wire [0:0] VPWR"),
        GATES.replace("assign rst_n", "assign VPB = VPWR; assign rst_n"),
        GATES
            .replace("A & VPWR & VPB & ~VGND & ~VNB", "VPWR ? A : 1'bz")
            .replace("rst_n, power_canary", "rst_n, output tri0 power_canary"),
        GATES
            .replace("A & VPWR & VPB & ~VGND & ~VNB", "VPWR ? A : 1'bx")
            .replace("output wire X", "output bit X"),
        GATES
            .replace(
                "output wire rst_n, power_canary",
                "output bit rst_n, output wire power_canary",
            )
            .replace("rst_n = power_canary", "rst_n = VPWR ? 1'b1 : 1'bx"),
        GATES.replace(
            "assign X = A & VPWR & VPB & ~VGND & ~VNB;",
            "assign VPB = 1'b0; assign X = VPWR;",
        ),
        GATES
            .replace(
                "input wire A, inout wire VPWR, VGND, VPB, VNB, output wire X);",
                "X,A,VPWR,VGND,VPB,VNB); input A,VPWR,VGND,VPB,VNB; output X; tri0 X;",
            )
            .replace("A & VPWR & VPB & ~VGND & ~VNB", "VPWR ? A : 1'bz"),
        GATES
            .replace(
                "input wire A, inout wire VPWR, VGND, VPB, VNB, output wire X);",
                "X,A,VPWR,VGND,VPB,VNB); input A,VPWR,VGND,VPB,VNB; output X; wire bit unused,X;",
            )
            .replace("A & VPWR & VPB & ~VGND & ~VNB", "VPWR ? A : 1'bx"),
    ] {
        b.put("dut.sv", &design);
        let error = run(&b, "icarus", &["--mode", "sampled"], 3);
        assert!(error.contains("SKY130"), "{error}");
        assert!(!b.0.join("cosim.zwf").exists());
    }

    b.put("dut.sv", GATES);
    let deck = String::from_utf8(b.read("d.sp")).unwrap();
    b.put("d.sp", &deck.replace("R2 ", "Vquiet quiet 0 0\nR2 "));
    b.put(
        "map.json",
        &PINS.replace(
            r#""VPWR","node":"vdd""#,
            r#""VPWR","node":"vdd","ref_node":"quiet","vdiff_low":0.4,"vdiff_high":0.8"#,
        ),
    );
    let error = run(&b, "icarus", &[], 3);
    assert!(
        error.contains("VPWR must sense against the rail return"),
        "{error}"
    );
}

#[test]
fn sky130_checks_power_pins_inside_the_selected_library_wrapper() {
    if !installed("iverilog") {
        return;
    }
    let b = gates();
    // The primitive is insensitive to the body connections. Even an
    // electrically identical substitute must fail the connectivity check.
    let library = r#"`timescale 1ps/1fs
primitive sky130_fd_sc_hd__udp_pg (Y, A, VPWR, VGND);
  output Y;
  input A, VPWR, VGND;
  table
    1 1 0 : 1;
    ? 0 0 : 0;
  endtable
endprimitive
module sky130_fd_sc_hd__buf (X,A,VPWR,VGND,VPB,VNB);
  output X;
  input A,VPWR,VGND,VPB,VNB;
  sky130_fd_sc_hd__udp_pg pg(X,A,VPWR,VGND);
endmodule
"#;
    let wrapper = GATES.replace(
        "assign X = A & VPWR & VPB & ~VGND & ~VNB;",
        "sky130_fd_sc_hd__buf base(.A(A),.X(X),.VPWR(VPWR),.VGND(VGND),.VPB(VPB),.VNB(VNB));",
    );
    b.put("dut.sv", &format!("{library}{wrapper}"));
    let doc = sampled(&b, &["--no-wave"], 0);
    assert_eq!(check(&doc, "sky130_power_pins")["status"].string(), "PASS");
    for (from, to, reason) in [
        (".VNB(VNB)", ".VNB(VGND)", "base.VNB"),
        (".VPB(VPB),", "", "base.VPB"),
        ("pg(X,A,VPWR,VGND)", "pg(X,A,VPB,VGND)", "pg.VPWR"),
    ] {
        b.put(
            "dut.sv",
            &format!("{library}{wrapper}").replacen(from, to, 1),
        );
        let error = run(&b, "icarus", &[], 3);
        assert!(error.contains(reason), "{error}");
        assert!(!b.0.join("cosim.zwf").exists());
    }
}

#[test]
fn sky130_checks_the_four_state_transport_of_the_selected_peer() {
    let b = gates();
    let xezim = installed("xezim");
    let verilator = verilator::available();
    let pg = GATES
        .replace("inout wire", "input wire")
        .replace("A & VPWR & VPB & ~VGND & ~VNB", "VPWR ? A : 1'bx")
        .replace("rst_n = power_canary", "rst_n = VPWR");
    b.put("dut.sv", &pg);
    let flags = ["--mode", "sampled", "--no-wave"];
    if xezim {
        let out = run(&b, "xezim", &flags, 5);
        let doc = json::parse(&out);
        assert_eq!(
            check(&doc, "sky130_power_pins")["status"].string(),
            "INCONCLUSIVE"
        );
    }
    if verilator {
        // Coercion of X to zero looks just like a correct low canary.
        let out = run(&b, "verilator", &flags, 3);
        assert!(out.contains("drive_bval"), "{out}");
        b.put(
            "dut.sv",
            &pg.replace(
                "assign rst_n",
                "assign zams_dpi::drive_bval = 0; assign rst_n",
            ),
        );
        let out = run(&b, "verilator", &flags, 3);
        assert!(out.contains("sky130_off_x"), "{out}");
        b.put("dut.sv", &pg);
    }
    #[cfg(unix)]
    {
        // A valid V4 wire layout alone cannot prove any gate connections.
        vhdl(&b, "ghdl", "good");
        b.put(
            "map.json",
            &PINS.replace(r#""ports":"#, r#""bindings":{"tie":{"good":1}},"ports":"#),
        );
        let out = run(&b, "ghdl", &flags, 3);
        assert!(out.contains("gate-level bindings unproven"), "{out}");
        b.put("map.json", PINS);
    }

    let deck = String::from_utf8(b.read("d.sp")).unwrap();
    b.put(
        "d.sp",
        &deck.replace("__sky130=1", "__sky130=1 cosim_power_vdd__sky130_off_x=1"),
    );
    if xezim {
        run(&b, "xezim", &flags, 0);
    }
    if verilator {
        // A top-level mask can forge the expected X even when the actual
        // buffer ignores all four power terminals and always drives one.
        let bypass = pg.replace("VPWR ? A : 1'bx", "A").replace(
            "assign rst_n",
            "assign zams_dpi::drive_bval = {~VPWR,1'b0}; assign rst_n",
        );
        b.put("dut.sv", &bypass);
        let error = run(&b, "verilator", &flags, 3);
        assert!(error.contains("drive_bval"), "{error}");

        // Encode the same power-good primitive on the existing DPI planes.
        let planes = pg
            .replace("output wire X", "output wire X, unknown")
            .replace("VPWR ? A : 1'bx", "A; assign unknown = ~VPWR")
            .replace(
                "sky130_fd_sc_hd__buf_1 gate",
                "wire mask; sky130_fd_sc_hd__buf_1 gate",
            )
            .replace(".X(power_canary)", ".X(power_canary),.unknown(mask)")
            .replace(
                "assign rst_n",
                "assign zams_dpi::drive_bval = {mask,1'b0}; assign rst_n",
            );
        b.put("dut.sv", &planes);
        run(&b, "verilator", &flags, 0);
    }
}

#[test]
fn sky130_requires_live_high_low_and_reset_evidence() {
    if !installed("iverilog") {
        return;
    }
    let b = gates();
    for (expr, code) in [("1'b1", 1), ("1'b0", 1), ("1'bx", 5)] {
        b.put(
            "dut.sv",
            &GATES.replace("A & VPWR & VPB & ~VGND & ~VNB", expr),
        );
        let bad = sampled(&b, &[], code);
        assert!(check(&bad, "sky130_power_pins")["reason"]
            .string()
            .contains("power_canary"));
    }
    b.put(
        "dut.sv",
        &GATES.replace("rst_n = power_canary", "rst_n = 1'b1"),
    );
    let bad = sampled(&b, &[], 1);
    assert_eq!(check(&bad, "power_reset")["status"].string(), "FAIL");
    assert_eq!(check(&bad, "sky130_power_pins")["status"].string(), "FAIL");
    b.put("dut.sv", GATES);
    let deck = String::from_utf8(b.read("d.sp")).unwrap();
    b.put("d.sp", &deck.replace("cosim_power_vdd__por_rst_n=-1", ""));
    assert!(run(&b, "icarus", &[], 3).contains("requires at least one monitored POR"));
    b.put("d.sp", &deck.replace("4.8p 0 6p 0", "4.8p 1 6p 1"));
    let untested = sampled(&b, &[], 5);
    assert_eq!(
        check(&untested, "sky130_power_pins")["status"].string(),
        "INCONCLUSIVE"
    );
    b.put(
        "map.json",
        &PINS.replace(
            r#""structure":"#,
            r#""report":{"report_only":true},"structure":"#,
        ),
    );
    let untested = sampled(&b, &[], 5);
    assert!(matches!(
        check(&untested, "sky130_power_pins")["binding"],
        Json::True
    ));
    b.put("d.sp", &deck);
    b.put(
        "dut.sv",
        &GATES.replace("rst_n = power_canary", "rst_n = 1'b1"),
    );
    let bad = sampled(&b, &[], 1);
    assert!(matches!(check(&bad, "power_reset")["binding"], Json::False));
    assert_eq!(check(&bad, "sky130_power_pins")["status"].string(), "FAIL");
}

#[test]
fn sky130_power_good_primitive_requires_explicit_off_x_and_known_recovery() {
    if !installed("iverilog") {
        return;
    }
    let b = gates();
    let pg = GATES
        .replace(
            "A & VPWR & VPB & ~VGND & ~VNB",
            "(VPWR && !VGND) ? A : 1'bx",
        )
        .replace("rst_n = power_canary", "rst_n = VPWR");
    b.put("dut.sv", &pg);
    sampled(&b, &[], 5);
    let deck = String::from_utf8(b.read("d.sp")).unwrap();
    b.put(
        "d.sp",
        &deck.replace("__sky130=1", "__sky130=1 cosim_power_vdd__sky130_off_x=1"),
    );
    let good = sampled(&b, &["--save-at", "6ps", "--save-state", "prefix"], 0);
    assert_eq!(check(&good, "sky130_power_pins")["status"].string(), "PASS");
    sampled(&b, &["--restart", "prefix"], 0);
    let error = run(
        &b,
        "icarus",
        &["--mode", "sampled", "--restart", "prefix", "--held-drive"],
        3,
    );
    assert!(error.contains("requires live exchanges"), "{error}");
    for bad in [
        pg.replace("? A :", "? 1'bx :"),
        pg.replace(": 1'bx", ": 1'bz"),
        pg.replace("rst_n = VPWR", "rst_n = power_canary"),
    ] {
        b.put("dut.sv", &bad);
        let doc = sampled(&b, &[], 5);
        assert_eq!(
            check(&doc, "sky130_power_pins")["status"].string(),
            "INCONCLUSIVE"
        );
    }
}

#[test]
fn same_local_rail_in_two_islands_has_independent_history() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    b.put(
        "e.sp",
        &DECK
            .replace("cosim_power_vdd__por_rst_n=-1", "")
            .replace("4.8p 0 6p 0", "4.8p 1 6p 1"),
    );
    let map = MAP
        .replace(r#"{"rail":"vdd"}"#, r#"{"rail":"x.vdd"},{"rail":"y.vdd"}"#)
        .replace(
            r#""settings""#,
            r#""islands":{"x":"d.sp","y":"e.sp"},"settings""#,
        )
        .replace(r#""node":"vdd""#, r#""node":"x.vdd""#)
        .replace(r#""node":"out""#, r#""node":"x.out""#)
        .replace(
            r#"{"t":5e-12,"probes":["vdd"]}"#,
            r#"{"t":1.91e-12,"probes":["y.vdd"]},{"t":3.9e-12,"probes":["x.vdd"]},
               {"t":5e-12,"probes":["x.vdd","y.vdd"]}"#,
        );
    b.put("map.json", &map);
    let doc = deterministic(
        &b,
        "icarus",
        &["--mode", "sampled", "--tick", "10fs", "--no-wave"],
        0,
    );
    for state in doc["checks"]
        .array()
        .iter()
        .filter(|c| c["kind"].string() == "power_state")
    {
        // Each island gets its own interior sample and all eleven seals.
        assert_eq!(state["reason"].string(), "expect ON, 12 samples");
    }
    let counts = doc["checks"]
        .array()
        .iter()
        .filter(|c| c["kind"].string() == "brownout")
        .map(|c| (c["name"].string(), c["value"].number()))
        .collect::<Vec<_>>();
    assert_eq!(counts, [("x.vdd", 1.), ("y.vdd", 0.)]);
    b.put(
        "map.json",
        &map.replace(r#""rail":"x.vdd""#, r#""rail":"vdd""#),
    );
    sampled(&b, &[], 3);
}

#[test]
fn rail_voltage_uses_the_named_return_and_rejects_ambiguous_pairs() {
    if !installed("iverilog") {
        return;
    }
    let b = bench();
    b.put(
        "d.sp",
        &DECK.replace("Vdd vdd 0", "Vref ret 0 0.5\nVdd vdd ret"),
    );
    let map = MAP
        .replace(r#""vdd":1"#, r#""vdd":"vdd","vss":"ret""#)
        .replace(r#""ref_node":"0""#, r#""ref_node":"ret""#)
        .replace(r#"["vdd"]"#, r#"["v(vdd,ret)"]"#);
    b.put("map.json", &map);
    let doc = sampled(&b, &[], 0);
    assert_eq!(check(&doc, "brownout")["t_s"].number(), 5e-12);
    b.put(
        "map.json",
        &map.replace(r#""node":"out""#, r#""node":"out","vss":"0""#),
    );
    let out = run(&b, "icarus", &[], 3);
    assert!(out.contains("ambiguous return"), "{out}");
    // The guard and reset use a fixed interface supply. The named return
    // still belongs to the domain, even in the absence of a load on it.
    b.put(
        "map.json",
        &map.replace(
            r#""settings":{"vdd":"vdd","vss":"ret"}"#,
            r#""settings":{"vdd":1},"domains":{"core":{"vdd":"vdd","vss":"ret"}}"#,
        ),
    );
    let doc = sampled(&b, &[], 0);
    assert_eq!(check(&doc, "brownout")["t_s"].number(), 5e-12);
}

#[test]
fn sky130_rejects_opaque_legacy_sv_wrapper_before_launch() {
    let b = gates();
    let out = b.run(
        &[
            "cosim",
            "d.sp",
            "dut.sv",
            "--connect",
            "map.json",
            "--top",
            "dut",
            "--digital-backend",
            "sv-cmd",
            "--digital-bin",
            "./must-not-run",
            "--json",
        ],
        3,
    );
    let doc = String::from_utf8(out.stdout).unwrap();
    assert!(doc.contains("SKY130 gate-level bindings unproven"), "{doc}");
    assert!(!b.0.join("cosim.zwf").exists());
}
