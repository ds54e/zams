//! Exercise the public probe, four-state stimulus and trace paths together.
#[cfg(unix)]
#[path = "../support/executable.rs"]
mod executable;
#[cfg(unix)]
#[allow(dead_code)]
#[path = "../../src/cosim/layout.rs"]
mod layout;

use crate::wave_a::{self, Bench};
use std::{fs, process::Output};

fn parity(b: &Bench, args: &[&str], code: i32, files: &[&str]) -> Output {
    let run = |n| b.run(&[args, &["--threads", n]].concat(), code);
    let one = run("1");
    let expected = files.iter().map(|name| b.read(name)).collect::<Vec<_>>();
    for file in files {
        fs::remove_file(b.0.join(file)).unwrap();
    }
    let four = run("4");
    assert_eq!(one.stdout, four.stdout, "{args:?}");
    assert_eq!(one.stderr, four.stderr, "{args:?}");
    for (name, bytes) in files.iter().zip(expected) {
        assert_eq!(b.read(name), bytes, "{name}");
    }
    one
}

fn rejected(out: Output, reason: &str) {
    assert!(out.stdout.is_empty(), "{out:?}");
    let err = String::from_utf8(out.stderr).unwrap();
    assert!(err.contains(reason), "expected {reason:?} in {err}");
}

const NESTED: &str = "nested probes
.subckt leaf ref
Vsrc Data[3] ref 2
R1 Data[3] Net<2> 1k
Rload Net<2> ref 1k
.ends
.subckt parent ref
X2 ref leaf
.ends
X1 0 parent
.tran 1n 3n
.end
";

#[test]
fn nested_bus_difference_branch_and_device_power_have_stable_columns() {
    let b = Bench::new();
    b.put("d.sp", NESTED);
    let list =
        "V(X1.X2.Data[3]),v( X1.X2.NET<2> , x1.x2.Data[3] ),I(X1.X2.VSRC),@X1.X2.RLOAD[p],v(GND)";
    let args = ["sim", "d.sp", "--probe", list];
    let out = parity(&b, &args, 0, &[]);
    let csv = String::from_utf8(out.stdout).unwrap();
    let mut lines = csv.lines();
    assert_eq!(
        lines.next().unwrap(),
        r#"time_s,v(x1.x2.data[3]),"v(x1.x2.net<2>,x1.x2.data[3])",i(x1.x2.vsrc),@x1.x2.rload[p],v(gnd)"#
    );
    for _ in 0..3 {
        let row: Vec<f64> = lines
            .next()
            .unwrap()
            .split(',')
            .map(|v| v.parse().unwrap())
            .collect();
        assert_eq!(&row[1..], &[2., -1., -0.001, 0.001, 0.]);
    }
    assert!(lines.next().is_none());
    let args = [&args[..], &["--wave-out", "out.zwf"]].concat();
    parity(&b, &args, 0, &["out.zwf"]);
}

#[test]
fn hierarchical_source_prefix_resolves_dotted_names_without_shadowing() {
    let b = Bench::new();
    let deck = NESTED.replace("X1", "X.1").replace("Vsrc", "V.sense");
    let alias = "I(V.X.1.X2.V.sense)";
    b.put("d.sp", &deck);
    for label in [
        alias,
        "i(v.x%2e1.x2.v.sense)",
        "I(v.X.1.X2.V%2ESENSE)",
        "i(x.1.x2.v.sense)",
    ] {
        let out = parity(&b, &["dc", "d.sp", "--probe", label], 0, &[]);
        assert_eq!(
            String::from_utf8(out.stdout).unwrap(),
            format!("{}\n-0.001\n", label.to_ascii_lowercase())
        );
    }
    let card = format!(".meas tran branch find {alias} at=1n\n.tran");
    b.put("d.sp", &deck.replace(".tran", &card));
    assert_eq!(
        parity(&b, &["sim", "d.sp"], 0, &[]).stderr,
        b"branch = -1.00000000000000002e-3\n"
    );

    let args = ["dc", "d.sp", "--probe", alias];
    b.put(
        "d.sp",
        &deck.replace(".tran", "V.X.1.X2.V.sense top 0 3\nRtop top 0 1k\n.tran"),
    );
    assert_eq!(
        parity(&b, &args, 0, &[]).stdout,
        b"i(v.x.1.x2.v.sense)\n-0.003\n"
    );
    b.put("d.sp", &deck.replace(".tran", "X.1.X2 0 leaf\n.tran"));
    rejected(parity(&b, &args, 3, &[]), "ambiguous SPICE name");
}

#[test]
fn scalar_trials_preserve_probe_order_and_reject_partial_lists() {
    let b = Bench::new();
    b.put("d.sp", NESTED);
    let mc = |list, code| {
        let args = [
            "mc",
            "d.sp",
            "--analysis",
            "op",
            "--runs",
            "4",
            "--probe",
            list,
        ];
        parity(&b, &args, code, &[])
    };
    assert_eq!(
        mc("V(X1.X2.Data[3]),i(X1.X2.Vsrc)", 0).stdout,
        b"run,v(x1.x2.data[3]),i(x1.x2.vsrc)\n0,2,-0.001\n1,2,-0.001\n2,2,-0.001\n3,2,-0.001\n"
    );
    rejected(mc("v(0),,i(x1.x2.vsrc)", 3), "invalid --probe");
    rejected(mc("i(a,b)", 3), "exactly one branch");
    rejected(mc("v(a,b)", 3), "differential --probe");
}

#[test]
fn probe_errors_keep_empty_entries_and_check_both_terminals_before_lookup() {
    let b = Bench::new();
    b.put("d.sp", NESTED);
    for (label, reason) in [
        ("", "empty argument"),
        ("   ", "empty argument"),
        (",v(0)", "invalid --probe"),
        ("v(0),,i(x1.x2.vsrc)", "invalid --probe"),
        ("v(0),", "invalid --probe"),
        ("v()", "node name"),
        ("i( )", "branch name"),
        ("p()", "invalid --probe"),
        ("P(X1.X2.Rload)", "invalid --probe"),
        ("v(,b)", "node name"),
        ("v(missing, )", "reference node"),
        ("v(missing,x1..n)", "reference node"),
        ("v(a,b,c)", "one or two nodes"),
        ("i(a,b)", "expected V(node"),
        ("i(x1.x2.)", "empty path component"),
        ("v(a[])", "empty brackets"),
        ("v(x1.a[3>)", "unmatched brackets"),
        ("v(x1.a<2)", "missing closing"),
        ("v(x%2.l)", "%2e"),
        ("v(i(x))", "unexpected character"),
        ("v(0)extra", "invalid --probe"),
    ] {
        rejected(
            parity(&b, &["sim", "d.sp", "--probe", label], 2, &[]),
            reason,
        );
    }
    for label in ["v(x1.x2.net<2>,missing)", "i(x1.x2.rload)"] {
        rejected(
            parity(&b, &["sim", "d.sp", "--probe", label], 3, &[]),
            "unknown probe",
        );
    }
}

#[test]
fn malformed_card_operands_cannot_disappear_beside_a_valid_probe() {
    let b = Bench::new();
    for token in [
        "V (missing)",
        "i (missing)",
        "P()",
        "p(a,b)",
        "P(x1..r)",
        "p(r[2>)",
        "p(r)junk",
    ] {
        b.put(
            "d.sp",
            &NESTED.replace(".tran", &format!(".probe tran v(0) {token}\n.tran")),
        );
        rejected(parity(&b, &["sim", "d.sp"], 3, &[]), "invalid .probe");
    }
    // Preserve advisory power syntax on .probe cards.
    b.put(
        "d.sp",
        &NESTED.replace(".tran", ".probe tran v(0) P(X1.X2.Rload)\n.tran"),
    );
    assert_eq!(
        b.run(&["sim", "d.sp"], 0).stdout,
        b.run(&["sim", "d.sp", "--probe", "v(0)"], 0).stdout
    );
}

#[test]
fn control_save_keeps_bare_vectors_named_after_probe_functions() {
    let b = Bench::new();
    b.put(
        "d.sp",
        "bare vectors\nV1 v 0 2\nR1 v i 1k\nR2 i p 1k\nR3 p 0 1k\n.tran 1n 3n\n.control\nsave v i p\nrun\n.endc\n.end\n",
    );
    let out = parity(&b, &["sim", "d.sp"], 0, &[]);
    assert!(out.stdout.starts_with(b"time_s,v(v),v(i),v(p)\n"));
}

const COSIM: &[&str] = &[
    "cosim",
    "d.sp",
    "dut.sv",
    "--top",
    "dut",
    "--connect",
    "map.json",
];
const HOST: &str = r#"{"schema_version":3,"structure":{"ports":{
"host":[{"port":"a","width":1,"init":"0"}],"d2a":[{"port":"q","node":"q"}]}}}"#;

#[test]
fn bad_stimulus_is_rejected_before_launching_the_peer() {
    let b = Bench::new();
    b.put("map.json", HOST);
    let args = [
        COSIM,
        &[
            "--digital-backend",
            "sv-cmd",
            "--digital-bin",
            "./unused",
            "--branch-stim",
            "drive.dtl",
        ],
    ]
    .concat();
    for (stim, reason) in [
        ("2 a x\n1 a z", "strictly increasing"),
        ("1 a x\n1 a z", "strictly increasing"),
        ("0 a 1", "on grid"),
        ("21 a 0", "on grid"),
        ("+1 a x", "on grid"),
        ("-1 a 0", "invalid digit"),
        ("1.5 a 0", "invalid digit"),
        ("18446744073709551616 a 0", "too large"),
        ("1 a xz", "expected 1 host bits"),
        ("1 a 2", "host bits"),
        ("1 a X", "host bits"),
        ("1 a Z", "host bits"),
        ("1 a 0 extra", "DTL line 2"),
    ] {
        b.put("drive.dtl", &format!("#zams.dtl/1 tick_fs=1000\n{stim}\n"));
        rejected(parity(&b, &args, 3, &[]), reason);
    }
    for header in ["", "#zams.dtl/1 tick_fs=10", "$timescale 0fs $end"] {
        b.put("drive.dtl", header);
        rejected(
            parity(&b, &args, 3, &[]),
            "expected #zams.dtl/1 tick_fs=1000",
        );
    }
    assert!(!b.0.join("cosim.events").exists());
}

#[test]
fn binary_vector_stimulus_rejects_nonfinite_drive_levels_and_bad_times() {
    let b = Bench::new();
    b.put("d.sp", "vectors\n.vec 'input.vec'\n.tran 1n 3n\n.end\n");
    let args = ["sim", "d.sp", "--probe", "v(q)"];
    for (rows, reason) in [
        ("vil NaN\n0 0", "non-finite scalar"),
        ("vih 1e500\n0 1", "non-finite scalar"),
        ("1 1\n0 0", "invalid binary .vec row"),
        ("1 1\n1 0", "invalid binary .vec row"),
        ("0 x", "invalid binary .vec row"),
        ("0 z", "invalid binary .vec row"),
    ] {
        b.put(
            "input.vec",
            &format!("radix 1\nio i\nvname q\ntunit ns\n{rows}\n"),
        );
        rejected(parity(&b, &args, 3, &[]), reason);
    }
}

#[test]
fn receiver_thresholds_must_be_finite_and_ordered() {
    let b = Bench::new();
    let args = [
        COSIM,
        &["--digital-backend", "sv-cmd", "--digital-bin", "./unused"],
    ]
    .concat();
    for (fields, reason) in [
        (
            r#""low_ratio":0.5,"high_ratio":0.5"#,
            "low_ratio < high_ratio",
        ),
        (
            r#""low_ratio":0.8,"high_ratio":0.2"#,
            "low_ratio < high_ratio",
        ),
        (
            r#""ref_node":"0","vdiff_low":0.1,"vdiff_high":0.1"#,
            "vdiff_low < vdiff_high",
        ),
        (
            r#""ref_node":"0","vdiff_low":1,"vdiff_high":-1"#,
            "vdiff_low < vdiff_high",
        ),
        (
            r#""ref_node":"0","vdiff_low":-1e400,"vdiff_high":0"#,
            "finite",
        ),
        (
            r#""ref_node":"0","vdiff_low":0,"vdiff_high":1e400"#,
            "finite",
        ),
        (r#""vdd":1e400"#, "finite"),
    ] {
        b.put(
            "map.json",
            &wave_a::MAP.replace(r#""node":"a""#, &format!(r#""node":"a",{fields}"#)),
        );
        rejected(parity(&b, &args, 3, &[]), reason);
    }
}

#[cfg(unix)]
#[test]
fn live_peer_checks_unsigned_ticks_drive_width_and_pin_values() {
    let b = Bench::new();
    b.put("map.json", HOST);
    let args = [
        COSIM,
        &[
            "--digital-backend",
            "sv-cmd",
            "--digital-bin",
            "./peer",
            "--no-wave",
        ],
    ]
    .concat();
    let version = layout::VERSION;
    let tag = version.strip_suffix("_RUNNER_V4").unwrap();
    let offer = layout::offer(1000, false, &["a:1".into()], &["q:1".into()]);
    let peer = |open, drive, word| {
        executable::write(
            &b.0.join("peer"),
            &format!(
                r#"#!/bin/sh
echo '{offer}'
read -r digest
echo "{version} $digest"
echo '{tag} {open}'
read -r sense
echo '{tag} {drive} {word}'
read -r ack
echo '{tag} 20'
read -r sense
echo '{tag} 20 1'
read -r ack
"#
            ),
        )
        .unwrap();
    };
    peer("00", "0", "z");
    parity(&b, &args, 0, &[]);
    for (open, drive, word, reason) in [
        ("+0", "0", "0", "unsigned decimal SV tick"),
        ("0", "+0", "0", "unsigned decimal SV tick"),
        ("0", "1", "0", "expected DRIVE"),
        ("0", "0", "x0", "incorrect SV pin width"),
        ("0", "0", "2", "invalid SV pin value"),
    ] {
        peer(open, drive, word);
        rejected(parity(&b, &args, 4, &[]), reason);
    }
}

#[test]
fn four_state_bus_round_trips_msb_first_at_one_and_four_threads() {
    if !wave_a::installed("iverilog") {
        return;
    }
    let b = Bench::new();
    b.put(
        "d.sp",
        "bus\nVdd vdd 0 1\nR0 q0 0 10k\nR1 q1 0 10k\nR2 q2 0 10k\nR3 q3 0 10k\n.tran 1p 6p\n.end\n",
    );
    b.put("dut.sv", "`timescale 1ps/1fs\nmodule dut(input wire [3:0] a,output wire [3:0] q); assign q=a; endmodule\n");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{
        "host":[{"port":"a","width":4,"init":"01xz"}],
        "d2a":[{"port":"q","nodes":["q0","q1","q2","q3"]}]}}}"#,
    );
    b.put(
        "drive.dtl",
        "#zams.dtl/1 tick_fs=1000\n1 a zx10\n2 a 1010\n3 a xz01\n4 a 01xz\n5 a 01xz\n6 a z0x1\n",
    );
    let args = [
        COSIM,
        &[
            "--digital-backend",
            "icarus",
            "--branch-stim",
            "drive.dtl",
            "--vcd-out",
            "bus.vcd",
        ],
    ]
    .concat();
    let out = parity(&b, &args, 0, &["cosim.events", "cosim.zwf", "bus.vcd"]);
    assert!(String::from_utf8(out.stdout)
        .unwrap()
        .contains("effective_edges=5\n"));
    let vcd = String::from_utf8(b.read("bus.vcd")).unwrap();
    assert!(vcd.starts_with("$timescale 1fs $end\n"));
    assert!(vcd.contains("$enddefinitions $end\n#0\n"));
    let bus = vcd
        .lines()
        .find(|line| line.ends_with(r#"\q[3:0] $end"#))
        .unwrap()
        .split_whitespace()
        .nth(3)
        .unwrap();
    let mut tick = "";
    let mut words = Vec::new();
    for line in vcd.lines() {
        if line.starts_with('#') {
            tick = line;
        } else if let Some((bits, id)) = line.split_once(' ') {
            if id == bus {
                words.push((tick, bits));
            }
        }
    }
    assert_eq!(
        words,
        [
            ("#0", "b01xz"),
            ("#1000", "bzx10"),
            ("#2000", "b1010"),
            ("#3000", "bxz01"),
            ("#4000", "b01xz"),
            ("#6000", "bz0x1")
        ]
    );
    let replay = b.run(
        &[
            "wave",
            "export",
            "cosim.zwf",
            "--format",
            "vcd",
            "--events",
            "cosim.events",
        ],
        0,
    );
    assert_eq!(replay.stdout, vcd.as_bytes());
}

#[test]
fn vcd_export_rejects_bad_event_headers_times_and_values_without_publishing() {
    let b = Bench::new();
    let mut w = zams_cli::zwf::Writer::new(
        fs::File::create(b.0.join("in.zwf")).unwrap(),
        &["time_s".into(), "d(q)".into()],
    )
    .unwrap();
    w.row(&[0., 0.]).unwrap();
    w.row(&[2e-12, 1.]).unwrap();
    w.finish().unwrap();
    let args = [
        "wave",
        "export",
        "in.zwf",
        "--format",
        "vcd",
        "--events",
        "in.events",
        "--out",
        "out.vcd",
    ];
    let zero = "0.0000000000000000\td2a\tq\t0\n";
    let one = "2.0000000000000000\td2a\tq\t1\n";
    // Two changes at one tick retain their order under a single VCD stamp.
    let mid = "1.0000000000000000\td2a\tq\t";
    b.put(
        "in.events",
        &format!("#tick_fs=1000\n{zero}{mid}x\n{mid}z\n{one}"),
    );
    b.run(&args, 0);
    let original = b.read("out.vcd");
    assert!(original.starts_with(b"$timescale 1fs $end\n"));
    assert!(original.ends_with(b"$enddefinitions $end\n#0\n0s1\n#1000\nxs1\nzs1\n#2000\n1s1\n"));
    for (bad, reason) in [
        ("#tick_fs=0\n", "tick_fs header"),
        ("#tick_fs=1ps\n", "tick_fs header"),
        ("#tick_fs=25\n", "tick_fs header"),
        (
            "$timescale 0fs $end\n$enddefinitions $end\n",
            "invalid cosim event",
        ),
        ("+0.0000000000000000\td2a\tq\t0\n", "invalid cosim event"),
        ("0.0000000000000001\td2a\tq\t1\n", "invalid cosim event"),
        ("0.0000000000000000\td2a\tq\t?\n", "invalid cosim event"),
        (
            "0.0000000000000000\td2a_real\tq\t7ff8000000000000\n",
            "invalid cosim event",
        ),
        (
            &format!("{zero}{one}1.0000000000000000\td2a\tq\tz\n"),
            "moved backwards",
        ),
        (
            &format!("{zero}{one}3.0000000000000000\td2a\tq\tz\n"),
            "after the final waveform row",
        ),
    ] {
        b.put("in.events", bad);
        rejected(b.run(&args, 3), reason);
        assert_eq!(b.read("out.vcd"), original);
    }
}
