use super::{column, success, Bench};

fn roundtrip(backend: &str, exe: &str) {
    let b = Bench::new();
    b.put("exact.sp", "IEEE binary64\nVtiny tiny 0 5e-324\nVnext n 0 1.0000000000000002\nRa a 0 10\nRb b 0 10\n.tran 1p 12p\n.end\n");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{
      "a2d_real":[{"port":"tiny","node":"tiny"},{"port":"near_one","node":"n"}],
      "d2a_real":[{"port":"v","r_port":"r","node":"a"},{"g_port":"g","j_port":"j","node":"b"}]
    }}}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
module sar(input [63:0] tiny, near_one, output [63:0] v, r, g, j);
    reg active = 1;
    initial #6.25 active <= 0;
    assign v = active ? $realtobits($bitstoreal(near_one)) : 64'b0;
    assign r = active ? $realtobits(10.0) : 64'b0;
    assign g = active ? $realtobits(0.25) : 64'b0;
    assign j = active ? $realtobits($bitstoreal(tiny)) : 64'b0;
endmodule"#,
    );
    for mode in ["event", "sampled"] {
        let wave = format!("{mode}.zwf");
        let events = format!("{mode}.events");
        let vcd = format!("{mode}.vcd");
        let stdout = success(b.cosim(
            "exact.sp",
            &[
                "--mode",
                mode,
                "--wave-grid",
                "uniform",
                "--digital-backend",
                backend,
                "--digital-bin",
                exe,
                "--wave-out",
                &wave,
                "--event-log",
                &events,
                "--vcd-out",
                &vcd,
            ],
        ));
        if mode == "event" {
            assert!(stdout.contains("ipc_exchanges=3\n"), "{stdout}");
        }
        let mut reader = b.wave(&wave);
        let log = String::from_utf8(b.bytes(&events)).unwrap();
        let trace = String::from_utf8(b.bytes(&vcd)).unwrap();
        for (direction, port, bits) in [
            ("a2d_real", "tiny", 1),
            ("a2d_real", "near_one", 0x3ff0000000000001),
            ("d2a_real", "j", 1),
            ("d2a_real", "v", 0x3ff0000000000001),
        ] {
            assert!(
                log.contains(&format!(
                    "0.0000000000000000\t{direction}\t{port}\t{bits:016x}\n"
                )),
                "{log}"
            );
            let label = format!("r({port})");
            assert_eq!(column(&mut reader, &label)[0].to_bits(), bits);
            let col = reader.labels().iter().position(|l| l == &label).unwrap();
            assert!(trace.contains(&format!("$var real 64 s{col} \\{label} $end")));
            assert!(trace.contains(&format!("r{:e} s{col}\n", f64::from_bits(bits))));
        }
        let pad = column(&mut reader, "v(a)");
        assert!((pad[4] - 0.5).abs() < 1e-9);
        assert!(pad[10].abs() < 1e-9);
        for port in ["v", "r", "g", "j"] {
            assert!(log.contains(&format!(
                "7.0000000000000000\td2a_real\t{port}\t0000000000000000\n"
            )));
        }
    }
}

#[cfg(unix)]
#[test]
fn hex64_icarus_and_cmd() {
    use std::{fs, os::unix::fs::PermissionsExt};
    roundtrip("icarus", "iverilog");
    let b = Bench::new();
    b.put(
        "peer",
        "#!/bin/sh\nset -eu\niverilog -g2012 -o \"$0.vvp\" \"$@\"\nexec vvp -n \"$0.vvp\"\n",
    );
    let wrapper = b.0.join("peer");
    fs::set_permissions(&wrapper, fs::Permissions::from_mode(0o700)).unwrap();
    roundtrip("sv-cmd", wrapper.to_str().unwrap());
}

#[test]
fn hex64_xezim() {
    if let Some(exe) = super::xezim::binary() {
        roundtrip("xezim", exe.to_str().unwrap());
    }
}

pub(super) fn mixed_fixture() -> Bench {
    let b = Bench::new();
    b.put(
        "mixed.sp",
        "Shared real and logic pad\nVdd vdd 0 1\nRpad pad 0 4\n.tran 0.1p 16p\n.end\n",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"sample_ps":4,"ports":{"io":[{"node":"pad","out":"q","oe":"en","in":"d"}],
        "d2a_real":[{"node":"pad","g_port":"g","j_port":"j"}],
        "a2d_real":[{"node":"pad","port":"sense","delta_abs":0.02}]}}}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
module sar(output q,en, input d, input [63:0] sense, output [63:0] j,g);
    reg active = 0;
    initial begin #4.25 active <= 1; #6 active <= 0; end
    assign en = 0;
    assign q = d;
    assign g = $realtobits(active ? 0.25 : 0.0);
    assign j = $realtobits(active ? -0.5 : 0.0);
    always @(sense) if ($bitstoreal(sense) < -0.99) $display("negative pad");
endmodule"#,
    );
    b
}

#[test]
fn mixed_split_and_norton_frames_track_the_loaded_voltage_on_both_grids() {
    let b = mixed_fixture();
    for grid in ["uniform", "adaptive"] {
        let events = format!("{grid}.events");
        let wave = format!("{grid}.zwf");
        let stdout = success(b.cosim(
            "mixed.sp",
            &[
                "--wave-grid",
                grid,
                "--event-log",
                &events,
                "--wave-out",
                &wave,
                "--vcd-out",
                &format!("{grid}.vcd"),
            ],
        ));
        assert!(stdout.contains("negative pad"));
        let mut reader = b.wave(&wave);
        let times = column(&mut reader, "time_s");
        let pairs = times
            .windows(2)
            .filter(|w| w[0] == w[1])
            .map(|w| w[0])
            .collect::<Vec<_>>();
        if grid == "adaptive" {
            assert_eq!(pairs, [5. * 1e-12, 11. * 1e-12]);
        } else {
            assert!(pairs.is_empty());
        }
        for label in ["v(pad)", "r(sense)"] {
            for (i, (&t, v)) in times.iter().zip(column(&mut reader, label)).enumerate() {
                let active = if times.get(i + 1) == Some(&t) {
                    5. * 1e-12 < t && t <= 11. * 1e-12
                } else {
                    (5. * 1e-12..11. * 1e-12).contains(&t)
                };
                let expected = if active { -1. } else { 0. };
                assert!((expected - v).abs() < 1e-7, "{grid} {label} {t} {v}");
            }
        }
    }
    assert_eq!(b.bytes("uniform.events"), b.bytes("adaptive.events"));
}

#[cfg(unix)]
#[test]
fn malformed_or_nonfinite_words_fail_before_publication() {
    use std::{fs, os::unix::fs::PermissionsExt};
    let b = Bench::new();
    b.put("pad.sp", "RNM peer\nRpad pad 0 50\n.tran 1p 4p\n.end\n");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a_real":[{"node":"pad","g_port":"g","j_port":"j"}]}}}"#,
    );
    b.put("dut.sv", "module sar(output [63:0] g,j); endmodule");
    for (words, error) in [
        ("0000", "16 hexadecimal digits"),
        ("+000000000000001", "16 hexadecimal digits"),
        ("000000000000000x", "16 hexadecimal digits"),
        ("0.00000000000000", "16 hexadecimal digits"),
        ("7ff0000000000000", "nonfinite d2a_real"),
        ("7ff8000000000000", "nonfinite d2a_real"),
        ("bff0000000000000", "invalid d2a_real Norton"),
        ("0000000000000000 0000000000000000", "unexpected fields"),
    ] {
        b.put("peer", &super::handshaking_peer(&format!(
            "#!/bin/sh\nprintf 'ZAMS_COSIM 0\\n'\nread -r sense\nprintf 'ZAMS_COSIM 0 0 {words} 0000000000000000\\n'\n"
        )));
        fs::set_permissions(b.0.join("peer"), fs::Permissions::from_mode(0o700)).unwrap();
        let out = b.cosim(
            "pad.sp",
            &["--digital-backend", "sv-cmd", "--digital-bin", "./peer"],
        );
        assert!(!out.status.success(), "{words}");
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(stderr.contains(error), "{words}: {stderr}");
        assert!(!b.0.join("cosim.events").exists());
        assert!(!b.0.join("cosim.zwf").exists());
    }
}

#[test]
fn output_only_drive_has_no_echo_and_preserves_signed_zero() {
    let b = Bench::new();
    b.put("drive.sp", "Drive only\nRpad pad 0 1\n.tran 1p 20p\n.end\n");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a_real":[{"node":"pad","port":"drive","r_ohm":1}]}}}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
module sar(output reg [63:0] drive = 64'h3ff0000000000000);
    initial #5 drive <= 64'h8000000000000000;
endmodule"#,
    );
    let out = success(b.cosim(
        "drive.sp",
        &["--wave-grid", "uniform", "--vcd-out", "real.vcd"],
    ));
    assert!(out.contains("ipc_exchanges=3\n"), "{out}");
    assert_eq!(String::from_utf8(b.bytes("cosim.events")).unwrap(),
        "0.0000000000000000\td2a_real\tdrive\t3ff0000000000000\n5.0000000000000000\td2a_real\tdrive\t8000000000000000\n");
    let mut reader = b.wave("cosim.zwf");
    assert_eq!(
        column(&mut reader, "r(drive)")[5].to_bits(),
        (-0.0f64).to_bits()
    );
    assert!(String::from_utf8(b.bytes("real.vcd"))
        .unwrap()
        .contains("r-0e0 "));
}

#[test]
fn dc_stamps_bias_the_first_sense_reply_and_follow_later_drives() {
    let b = Bench::new();
    b.put(
        "init.sp",
        "DC bias\nRa a 0 4\nRb b 0 2\n.tran 1p 4p\n.end\n",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{
        "d2a_real":[{"node":"a","port":"v","r_port":"r","dc_v":2,"dc_r_ohm":4},
                    {"node":"b","g_port":"g","j_port":"j","dc_g":0.5,"dc_j":-2}],
        "a2d_real":[{"node":"a","port":"va"},{"node":"b","port":"vb"}]
    }}}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
module sar(input [63:0] va, vb, output [63:0] v, r, g, j);
    reg active=1;
    initial #2 active=0;
    assign v=$realtobits(active ? 2.0 : 0.0);
    assign r=$realtobits(4.0);
    assign g=$realtobits(0.5);
    assign j=$realtobits(-2.0);
    initial begin
        @(va); #0;
        if ($time != 0 || va !== $realtobits(1.0) || vb !== $realtobits(-2.0))
            $fatal(1, "incorrect DC bias");
    end
endmodule"#,
    );
    success(b.cosim("init.sp", &["--wave-grid", "uniform"]));
    let mut wave = b.wave("cosim.zwf");
    assert_eq!(column(&mut wave, "v(a)"), [1., 1., 0., 0., 0.]);
    assert_eq!(column(&mut wave, "v(b)"), [-2.; 5]);
}

#[test]
fn floating_dc_node_and_first_drive_mismatch_report_the_cause() {
    let b = Bench::new();
    b.put(
        "float.sp",
        "Capacitive load\nCload gate 0 1p\n.tran 1p 4p\n.end\n",
    );
    b.put(
        "dut.sv",
        "module sar(output [63:0] v); assign v = $realtobits(1.0); endmodule",
    );
    for (dc, expected) in [
        ("", "COSIM-FLOATING-DC-NODE"),
        (r#","dc_v":0"#, "COSIM-DC-MISMATCH"),
        (r#","dc_g":0.5,"dc_j":0.5"#, "COSIM-DC-MISMATCH"),
        (r#","dc_v":1"#, ""),
    ] {
        b.put(
            "map.json",
            &format!(r#"{{"schema_version":3,"structure":{{"ports":{{"d2a_real":[{{"node":"gate","port":"v","r_ohm":1{dc}}}]}}}}}}"#),
        );
        let result = b.cosim("float.sp", &[]);
        if expected.is_empty() {
            success(result);
            assert_eq!(column(&mut b.wave("cosim.zwf"), "v(gate)")[0], 1.);
        } else {
            let err = String::from_utf8(result.stderr).unwrap();
            assert!(!result.status.success() && err.contains(expected), "{err}");
            if dc.is_empty() {
                assert!(err.contains("gate"), "{err}");
            }
            assert!(!b.0.join("cosim.events").exists() && !b.0.join("cosim.zwf").exists());
        }
    }
}

#[test]
fn two_norton_drivers_share_a_load_and_release_independently() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "Parallel Norton drivers\nRload pad 0 4\n.tran 0.5p 10p\n.end",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a_real":[{"node":"pad","g_port":"g1","j_port":"j1"},
        {"node":"pad","g_port":"g2","j_port":"j2"}]}}}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
module sar(output [63:0] g1,j1,g2,j2);
    reg [1:0] phase=0;
    initial begin #3 phase<=1; #3 phase<=2; #3 phase<=3; end
    assign g1=$realtobits(phase<2 ? 0.5 : 0.0);
    assign j1=$realtobits(phase==0 ? 2.0 : phase==1 ? -2.0 : 0.0);
    assign g2=$realtobits(phase==0 ? 0.25 : phase<3 ? 1.0 : 0.0);
    assign j2=$realtobits(phase==0 ? -1.0 : phase<3 ? 4.0 : 0.0);
endmodule"#,
    );
    let mut peers = vec![("icarus", "iverilog".into())];
    peers.extend(super::xezim::binary().map(|p| ("xezim", p)));
    for (backend, bin) in peers {
        let events = format!("{backend}.events");
        success(b.cosim(
            "dut.sp",
            &[
                "--wave-grid",
                "uniform",
                "--digital-backend",
                backend,
                "--digital-bin",
                bin.to_str().unwrap(),
                "--wave-out",
                backend,
                "--event-log",
                &events,
            ],
        ));
        let mut wave = b.wave(backend);
        let pad = column(&mut wave, "v(pad)");
        for (i, v) in pad.iter().enumerate() {
            let [g1, j1, g2, j2]: [f64; 4] = [
                [0.5, 2., 0.25, -1.],
                [0.5, -2., 1., 4.],
                [0., 0., 1., 4.],
                [0., 0., 0., 0.],
            ][i / 3];
            assert!((v - (j1 + j2) / (0.25 + g1 + g2)).abs() < 1e-10, "{i} {v}");
            for (port, word) in [("g1", g1), ("j1", j1), ("g2", g2), ("j2", j2)] {
                assert_eq!(
                    column(&mut wave, &format!("r({port})"))[i].to_bits(),
                    word.to_bits()
                );
            }
        }
    }
}

#[test]
fn differential_levels_and_signed_slope_publish_voltage_at_the_physical_crossing() {
    let b = Bench::new();
    b.put("rx.sp", "Moving reference\nVref ref 0 PWL(0 0.25 8p 1.25)\nVdiff pad ref PWL(0 0 4p 1 8p -1)\n.tran 0.125p 8p\n.end");
    b.put("map.json", r#"{"schema_version":3,"structure":{"sample_ps":8,"ports":{"a2d_real":[{"port":"rx","node":"pad","ref_node":"ref","levels":[0.125,0.375],"slope":-2.5e11},{"port":"single","node":"pad","ref_node":"ref","levels":[0.5]}]}}}"#);
    b.put("dut.sv", "module sar(input [63:0] rx, single); endmodule");
    for mode in ["event", "sampled"] {
        let events = format!("{mode}.events");
        success(b.cosim(
            "rx.sp",
            &["--mode", mode, "--wave-out", mode, "--event-log", &events],
        ));
        let log = String::from_utf8(b.bytes(&events)).unwrap();
        let expected = [
            (0., 0.),
            (0.5, 0.125),
            (1.5, 0.375),
            (4., 1.),
            (5.25, 0.375),
            (5.75, 0.125),
        ];
        let rx = log.lines().filter(|line| line.contains("\trx\t"));
        let single = log.lines().filter(|line| line.contains("\tsingle\t"));
        let repeated = [(0., 0.), (2., 0.5), (5., 0.5)];
        assert_eq!(rx.clone().count(), expected.len(), "{log}");
        assert_eq!(single.clone().count(), repeated.len(), "{log}");
        for (line, (ps, voltage)) in rx.zip(expected).chain(single.zip(repeated)) {
            let words: Vec<_> = line.split('\t').collect();
            assert_eq!(words[1], "a2d_real");
            let (whole, fraction) = words[0].split_once('.').unwrap();
            let time = whole.parse::<f64>().unwrap()
                + u64::from_str_radix(fraction, 16).unwrap() as f64 * 2f64.powi(-64);
            let sample = f64::from_bits(u64::from_str_radix(words[3], 16).unwrap());
            assert!(
                (time - ps).abs() < 1e-8 && (sample - voltage).abs() < 1e-10,
                "{line}"
            );
        }
    }
}

#[test]
fn loaded_split_port_ramps_match_ngspice_and_backend_worker_matrix() {
    split_port_ramps(None);
}

#[test]
#[ignore = "requires third_party/osdi with ngspice-47"]
fn loaded_split_port_ramps_replay_ngspice47() {
    let bundle =
        zams_api::clean_canonicalize(&zams_cli::env_compat::osdi_dir(None).unwrap()).unwrap();
    split_port_ramps(Some(&bundle));
}

fn split_port_ramps(oracle_bundle: Option<&std::path::Path>) {
    use std::{fs, process::Command};
    let b = Bench::new();
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
module sar(input [63:0] sense, output [63:0] g, j, v, r);
    reg [1:0] phase = 0;
    reg en = 0;
    initial begin #4 phase <= 1; #4 phase <= 2; #8 phase <= 3; end
    initial begin #3 en <= 1; #27 en <= 0; end
    assign g = $realtobits(phase==0 ? 0.01 : phase==1 ? 0.03 : phase==2 ? 0.005 : 0.0);
    assign j = $realtobits(phase==0 ? 0.005 : phase==1 ? 0.035 : phase==2 ? -0.01 : 0.0);
    assign v = $realtobits(en ? 0.5 : 0.0);
    assign r = $realtobits(en ? 25.0 : 0.0);
    initial begin
        @(sense);
        if ($bitstoreal(sense) != 0.125) $fatal(1, "bad split-port DC sense");
    end
endmodule"#,
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{
        "io_real":[{"node":"pad","g_out":"g","j_out":"j","v_in":"sense",
                    "ref_node":"ref","delta_abs":0.025,"dc_g":0.01,"dc_j":0.005,"tr_ps":8}],
        "d2a_real":[{"node":"pad","port":"v","r_port":"r","tr_ps":4}]
    }}}"#,
    );
    let mut peers = vec![("icarus", "iverilog".into())];
    peers.extend(super::xezim::binary().map(|p| ("xezim", p)));
    for (load, extra) in [("resistive", ""), ("rc", "Cload pad 0 25f")] {
        b.put("pad.sp", &format!("Two ramped sources\nVref ref 0 0.125\nRload pad 0 100\n{extra}\n.tran 0.02p 42p\n.end\n"));
        let mut baseline = None;
        for (backend, exe) in &peers {
            for threads in ["1", "20"] {
                let prefix = format!("{load}-{backend}-{threads}");
                let wave = format!("{prefix}.zwf");
                let events = format!("{prefix}.events");
                let out = success(b.cosim(
                    "pad.sp",
                    &[
                        "--threads",
                        threads,
                        "--wave-grid",
                        "uniform",
                        "--digital-backend",
                        backend,
                        "--digital-bin",
                        exe.to_str().unwrap(),
                        "--wave-out",
                        &wave,
                        "--event-log",
                        &events,
                    ],
                ));
                let hashes: Vec<_> = out
                    .lines()
                    .filter(|l| {
                        l.starts_with("committed_trajectory_hash=")
                            || l.starts_with("event_log_hash=")
                    })
                    .map(str::to_owned)
                    .collect();
                assert_eq!(hashes.len(), 2);
                let result = (hashes, b.bytes(&events), b.bytes(&wave));
                if let Some(reference) = &baseline {
                    assert!(reference == &result, "parity failed for {prefix}");
                    continue;
                }
                baseline = Some(result);
                let mut reader = b.wave(&wave);
                let volts = column(&mut reader, "v(pad)");
                assert_eq!(volts.len(), 43);
                assert_eq!(column(&mut reader, "r(sense)")[0], 0.125);
                let Some(bundle) = oracle_bundle else {
                    continue;
                };
                let samples = column(&mut reader, "time_s")
                    .iter()
                    .zip(volts)
                    .map(|(t, v)| format!("{t:e} {v:e}\n"))
                    .collect::<String>();
                fs::write(b.0.join("samples"), samples).unwrap();
                let script = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                    .join("tests/cosim/rnm_replay.py");
                let replay = || {
                    Command::new(if cfg!(windows) { "python" } else { "python3" })
                        .current_dir(&b.0)
                        .arg("-B")
                        .env("PYTHONOPTIMIZE", "1")
                        .arg(&script)
                        .arg(&events)
                        .arg(bundle)
                        .output()
                        .unwrap()
                };
                eprint!("{load} {}", success(replay()));
                b.put("samples", "0 10.0\n");
                let failed = replay();
                assert!(!failed.status.success());
                assert!(String::from_utf8_lossy(&failed.stderr)
                    .contains("pad: error exceeds voltage tolerance"));
            }
        }
    }
}

#[test]
fn filelist_native_real_roundtrip_preserves_binary64_and_packed_ports() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "native real\nVin n 0 1.0000000000000002\nRload a 0 10\n.tran 1p 4p\n.end\n",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{
        "a2d_real":[{"port":"sense","node":"n"}],
        "d2a_real":[{"port":"drive","r_port":"resistance","node":"a"}]
    }}}"#,
    );
    std::fs::create_dir(b.0.join("rtl")).unwrap();
    std::fs::create_dir(b.0.join("inc")).unwrap();
    b.put(
        "project.f",
        "+incdir+inc +define+BITS=64\n-f rtl/design.f\n",
    );
    b.put("rtl/design.f", "load.sv top.sv\n");
    b.put("inc/value.svh", "`define LOAD 10.0\n");
    b.put(
        "rtl/load.sv",
        r#"`include "value.svh"
module load(output [63:0] r);
    assign r = $realtobits(`LOAD);
endmodule
"#,
    );
    b.put(
        "rtl/top.sv",
        r#"module sar #(parameter int N = `BITS)
    (input real sense, output real drive, output wire [N-1:0] resistance);
    assign drive = sense;
    load u_load(.r(resistance));
endmodule
"#,
    );
    let mut peers = vec![("icarus", std::path::PathBuf::from("iverilog"))];
    peers.extend(super::xezim::binary().map(|bin| ("xezim", bin)));
    for (backend, bin) in peers {
        for mode in ["event", "sampled"] {
            let path = format!("{backend}-{mode}.zwf");
            success(b.run(&[
                "cosim",
                "--netlist",
                "dut.sp",
                "--top",
                "sar",
                "--connect",
                "map.json",
                "-f",
                "project.f",
                "--digital-backend",
                backend,
                "--digital-bin",
                bin.to_str().unwrap(),
                "--mode",
                mode,
                "--wave-out",
                &path,
                "--event-log",
                &format!("{backend}-{mode}.events"),
            ]));
            let mut wave = b.wave(&path);
            assert_eq!(
                column(&mut wave, "r(drive)")[0].to_bits(),
                0x3ff0000000000001
            );
            assert_eq!(column(&mut wave, "r(resistance)")[0], 10.);
        }
    }
}
