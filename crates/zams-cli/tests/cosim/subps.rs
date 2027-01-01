use super::{column, success, xezim, Bench};
use std::path::PathBuf;

fn fixture() -> Bench {
    let b = Bench::new();
    b.put("dut.sv", include_str!("cdr_tdc.sv"));
    b.put("map.json", include_str!("cdr_tdc.json"));
    b.put("cdr.sp", include_str!("cdr_tdc.sp"));
    b
}

fn tdc_samples(stdout: &str) -> Vec<(u64, u64)> {
    stdout
        .lines()
        .filter_map(|s| s.strip_prefix("TDC "))
        .map(|s| {
            let (clock, delay) = s.split_once(' ').unwrap();
            (clock.parse().unwrap(), delay.parse().unwrap())
        })
        .collect()
}

#[test]
fn cdr_tdc_discriminates_sub_ps_delays_with_bit_exact_backend_and_worker_parity() {
    let b = fixture();
    let mut peers = vec![("icarus", PathBuf::from("iverilog"))];
    peers.extend(xezim::binary().map(|bin| ("xezim", bin)));
    for (tick, fs) in [
        ("1ps", 1000_u64),
        ("100fs", 100),
        ("10fs", 10),
        #[cfg(unix)]
        ("1fs", 1),
    ] {
        let mut reference = None;
        for (backend, bin) in &peers {
            for threads in ["1", "20"] {
                let id = format!("{tick}-{backend}-{threads}");
                let wave = format!("{id}.zwf");
                let log = format!("{id}.events");
                let vcd = format!("{id}.vcd");
                let stdout = success(b.cosim_top(
                    "cdr.sp",
                    "cdr_tdc",
                    &[
                        "--tick",
                        tick,
                        "--sync",
                        if fs == 1 { "auto" } else { "sv" },
                        "--digital-backend",
                        backend,
                        "--digital-bin",
                        bin.to_str().unwrap(),
                        "--threads",
                        threads,
                        "--wave-out",
                        &wave,
                        "--event-log",
                        &log,
                        "--vcd-out",
                        &vcd,
                    ],
                ));
                let samples = tdc_samples(&stdout);
                let events = String::from_utf8(b.bytes(&log)).unwrap();
                if fs == 1000 {
                    assert!(!events.starts_with('#'));
                } else {
                    assert!(events.starts_with(&format!("#tick_fs={fs}\n")));
                }
                let digest = zams_solve::fnv1a(zams_solve::FNV_OFFSET, events.as_bytes());
                assert!(stdout.contains(&format!("event_log_hash={digest:016x}")));
                let projected = String::from_utf8(b.bytes(&vcd)).unwrap();
                assert_eq!(samples.len(), 3);
                for (i, (&(clock, delay), truth)) in samples.iter().zip([207, 393, 287]).enumerate()
                {
                    // The recovered D2A edge is observed independently in the log.
                    let nominal = (i as u64 + 2) * 40_000;
                    if fs == 1 {
                        // The 603 fs crossing lies on a tick boundary. A root
                        // just above it is delivered one femtosecond later.
                        assert!((nominal + 603..=nominal + 604).contains(&clock));
                    } else {
                        assert_eq!(clock, nominal + 603_u64.div_ceil(fs) * fs);
                    }
                    assert!(events.lines().any(
                        |s| s == format!("{}.0000000000000000\td2a\trecovered\t1", clock / fs)
                    ));
                    assert!(projected.lines().any(|s| s == format!("#{clock}")));
                    if fs == 1000 {
                        assert_eq!(delay, 0);
                    } else {
                        assert!(delay.abs_diff(truth) <= fs, "{id}: {delay} vs {truth} fs");
                    }
                }
                let recording = (events, b.bytes(&wave), projected, samples);
                if let Some(first) = &reference {
                    assert!(first == &recording, "recording or TDC mismatch for {id}");
                } else {
                    reference = Some(recording);
                }
            }
        }
    }
}

#[test]
fn rejects_one_fs_before_opening_inputs() {
    let b = Bench::new();
    for (tick, args) in [
        ("1fs", &[][..]),
        ("1fs", &["--sync", "sv"]),
        (
            "1fs",
            &[
                "--sync",
                "auto",
                "--digital-backend",
                "sv-cmd",
                "--digital-bin",
                "wrapper",
            ],
        ),
        ("0", &[]),
        ("1.0ps", &[]),
    ] {
        let out = b.run(&[&["cosim", "--tick", tick][..], args].concat());
        let err = String::from_utf8(out.stderr).unwrap();
        assert!(!out.status.success() && err.contains("--tick"), "{err}");
        if tick == "1fs" {
            assert!(
                err.contains("IEEE 1800 Active region")
                    && err.contains("ACK")
                    && err.contains("vpi"),
                "{err}"
            );
        }
    }
}

#[test]
fn fine_tick_preserves_physical_grid_and_checkpoint_units() {
    for mode in ["event", "sampled"] {
        let b = fixture();
        b.put(
            "cdr.sp",
            &include_str!("cdr_tdc.sp").replace("176p", "176.2p"),
        );
        let run = |name: &str, tick: &str, extra: &[&str]| {
            b.cosim_top(
                "cdr.sp",
                "cdr_tdc",
                &[
                    &[
                        "--tick",
                        tick,
                        "--mode",
                        mode,
                        "--wave-grid",
                        "uniform",
                        "--wave-out",
                        &format!("{name}.zwf"),
                        "--event-log",
                        &format!("{name}.events"),
                    ][..],
                    extra,
                ]
                .concat(),
            )
        };
        let saved = run(
            "saved",
            "10fs",
            &["--save-at", "80ps", "--save-state", "image"],
        );
        let cut = String::from_utf8_lossy(&saved.stderr);
        assert!(
            cut.contains(if mode == "event" { "80610 fs" } else { "80 ps" }),
            "{cut}"
        );
        success(saved);
        let mut reader = b.wave("saved.zwf");
        let times = column(&mut reader, "time_s");
        assert_eq!(times.len(), 178);
        for (ps, t) in times[..177].iter().enumerate() {
            assert_eq!(*t, (ps * 100) as f64 * 1e-14);
        }
        assert_eq!(times[177], 17620. * 1e-14);
        success(run("restored", "10fs", &["--restart", "image"]));
        for ext in ["zwf", "events"] {
            assert!(b.bytes(&format!("saved.{ext}")) == b.bytes(&format!("restored.{ext}")));
        }
        let image = b.bytes("image");
        let header = b"ZAMSCOSIMCKP4".len() + 64 + 8;
        assert_eq!(&image[header + 1..header + 9], &10_u64.to_le_bytes());
        let wrong = run("wrong", "100fs", &["--restart", "image"]);
        assert!(!wrong.status.success());
        assert!(String::from_utf8_lossy(&wrong.stderr).contains("COSIM-RESTORE-DIVERGED"));
    }
}

#[test]
fn event_stop_outside_the_exact_tick_range_fails_before_recording() {
    let b = fixture();
    b.put("long.sp", "long event run\nVdd vdd 0 1\n.tran 1 91\n.end");
    let out = b.cosim_top("long.sp", "cdr_tdc", &["--tick", "10fs"]);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success() && err.contains("XWF2 timestamp precision loss"),
        "{err}"
    );
    assert!(!b.0.join("cosim.zwf").exists());
}

fn timing_map(data: &str, clock: &str) -> String {
    format!(
        r#""checks":{{"setup_hold":[{{"name":"io","data":"{data}","clock":"{clock}","data_edge":"rising","report_only":true,"setup_ps":1,"hold_ps":0.3}}]}}"#
    )
}

fn margins(report: &str) -> [f64; 4] {
    ["physical_setup", "physical_hold", "wire_setup", "wire_hold"].map(|key| {
        let prefix = format!("timing_io_{key}_slack_s = ");
        report
            .lines()
            .find_map(|s| s.strip_prefix(&prefix))
            .unwrap()
            .parse()
            .unwrap()
    })
}

fn replayed_clock(launch: &str) -> Bench {
    let b = Bench::new();
    b.put(
        "dut.sv",
        &format!(
            "`timescale 1ps/1ps
module dut(input ck, output reg q);
  initial q=0;
  always @({launch} ck) q<=~q;
endmodule"
        ),
    );
    b.put(
        "dut.sp",
        "RC clock
.param td=1n
Vc ck 0 PULSE(0 1 {td} 100p 100p 900p 2n)
R1 ck a 1k
C1 a 0 100f
Rq q 0 10k
.tran 20p 10n
.end",
    );
    b
}

fn replay_map(limits: &str) -> String {
    format!(
        r#"{{"schema_version":3,"structure":{{"settings":{{"vdd":1.0}},"ports":{{
        "a2d":[{{"port":"ck","node":"a"}}],"d2a":[{{"port":"q","node":"q"}}]}}}},
        "checks":{{"setup_hold":[{{"name":"io","data":"q","clock":"ck",{limits}}}]}}}}"#
    )
}

#[test]
fn setup_hold_replayed_clock_cannot_follow_its_toggle_output() {
    let b = replayed_clock("posedge");
    let map = replay_map(r#""setup_ps":100,"hold_ps":0"#);
    b.put("map.json", &map);
    for (td, tick) in [
        ("td=1.00005n", "1ps"),
        ("td=1.0005n", "100fs"),
        ("td=1.0005n", "10fs"),
    ] {
        let report = super::expect_code(
            b.cosim_top(
                "dut.sp",
                "dut",
                &[
                    "--digital-backend",
                    "icarus",
                    "--no-wave",
                    "--tick",
                    tick,
                    "--set",
                    td,
                ],
            ),
            0,
        );
        let [setup, hold, wire_setup, wire_hold] = margins(&report);
        assert!((setup - 1.9e-9).abs() <= 1e-12, "{report}");
        assert!((wire_setup - 1.9e-9).abs() <= 1e-12, "{report}");
        assert_eq!((hold, wire_hold), (0., 0.));
    }
    // Both thresholds of a 10 fs ramp precede the replayed root. Its
    // near threshold still violates a 5 fs hold requirement.
    b.put(
        "map.json",
        &map.replace(r#""vdd":1.0"#, r#""vdd":1.0,"tr_ps":0.01"#)
            .replace(r#""hold_ps":0"#, r#""hold_ps":0.005"#),
    );
    let report = super::expect_code(
        b.cosim_top(
            "dut.sp",
            "dut",
            &[
                "--digital-backend",
                "icarus",
                "--no-wave",
                "--set",
                "td=1.00005n",
            ],
        ),
        1,
    );
    let [setup, hold, ..] = margins(&report);
    assert!((setup - 1.9e-9).abs() < 1e-12, "{report}");
    assert!((hold + 1.7e-15).abs() < 1e-18, "{report}");
}

#[test]
fn replayed_clock_hold_counts_only_selected_capture_edges() {
    // Each delay puts the launching edge just past DRIVE on replay. A falling
    // launch is half a cycle after the default capture, but coincident with
    // a falling capture. The 10 ns run has five rises and four falls.
    for (launch, td, edge, captures, slack_ps) in [
        ("posedge", "td=1.00005n", None, 5., -100.),
        ("negedge", "td=1.00001n", None, 5., 900.),
        ("negedge", "td=1.00001n", Some("falling"), 4., -100.),
        ("negedge", "td=1.00001n", Some("both"), 9., -100.),
    ] {
        let b = replayed_clock(launch);
        let mut limits = String::from(r#""hold_ps":100"#);
        if let Some(edge) = edge {
            limits.push_str(&format!(r#","clock_edge":"{edge}""#));
        }
        b.put("map.json", &replay_map(&limits));
        let report = super::expect_code(
            b.cosim_top(
                "dut.sp",
                "dut",
                &[
                    "--digital-backend",
                    "icarus",
                    "--no-wave",
                    "--json",
                    "--set",
                    td,
                ],
            ),
            i32::from(slack_ps < 0.),
        );
        let doc = super::json::parse(&report);
        let timing = &doc["summary"]["timing"].array()[0];
        for domain in ["physical", "wire"] {
            assert_eq!(timing[domain]["captures"].number(), captures, "{report}");
            let hold = timing[domain]["worst"].array()[0]["slack_s"].number();
            assert!((hold * 1e12 - slack_ps).abs() < 1., "{report}");
        }
    }
}

#[test]
fn timing_checks_do_not_pass_with_dropped_delays_2104_2117() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "Capture clock\nVdd vdd 0 1\nVa a 0 PULSE(0 1 1n 10p 10p 490p 1n)\nRq q 0 10k\n.tran 10p 6n\n.end",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{
            "a2d":[{"port":"a","node":"a"}],"d2a":[{"port":"q","node":"q"}]}},
            "checks":{"setup_hold":[{"name":"io","data":"q","clock":"a","setup_ps":200,"hold_ps":0}]}}"#,
    );
    let verilator = super::verilator::available();
    let xezim = xezim::binary();
    const UNUSED: &str = "module unused(output X, input A); buf #(100,900) (X,A); endmodule";
    for (driver, library, unsupported) in [
        ("buf #(100,900) (q, r);", "", Some("RISEFALLDLY")),
        ("dly u(q, r);", "", Some("specify")),
        ("buf #900 (q, r);", "", None),
        ("buf #900 (q, r);", UNUSED, None),
    ] {
        // The specify path is unreachable in the buf cases.
        b.put(
            "dut.sv",
            &format!(
                "`timescale 1ps/1ps
                module dly(output X, input A);
                    buf (X, A);
                    specify (A => X) = 900; endspecify
                endmodule
                module dut(input wire a, output wire q);
                    reg r = 0;
                    always @(posedge a) r <= ~r;
                    {driver}
                endmodule
                {library}"
            ),
        );
        let run = |backend, bin| {
            b.cosim_top(
                "dut.sp",
                "dut",
                &[
                    "--digital-backend",
                    backend,
                    "--digital-bin",
                    bin,
                    "--no-wave",
                ],
            )
        };
        let violation = |out| {
            let report = super::expect_code(out, 1);
            // 1000 ps period - 900 ps propagation - 200 ps setup.
            assert!(
                (margins(&report)[2] / 1e-12 + 100.).abs() < 1e-6,
                "{report}"
            );
        };
        violation(run("icarus", "iverilog"));
        if let Some(bin) = &xezim {
            violation(run("xezim", bin.to_str().unwrap()));
        }
        if verilator {
            let out = run("verilator", "verilator");
            // Verilator 5.020 diagnoses even unused cells at parse time.
            // If the compiler accepts that library, the live delay must still apply.
            if library == UNUSED && out.status.code() == Some(3) {
                let err = String::from_utf8_lossy(&out.stderr);
                assert!(err.contains("%Error-RISEFALLDLY"), "{err}");
            } else if let Some(reason) = unsupported {
                let err = String::from_utf8_lossy(&out.stderr);
                assert_eq!(out.status.code(), Some(3), "{driver}: {out:?}");
                assert!(err.contains(reason), "{driver}: {out:?}");
            } else {
                violation(out);
            }
        }
    }
}

#[test]
fn timing_checks_cdr_dense_and_delivered_edges() {
    let b = fixture();
    b.put(
        "map.json",
        &include_str!("cdr_tdc.json").replacen(
            '{',
            &format!("{{{},", timing_map("data", "pilot")),
            1,
        ),
    );
    // Independent ngspice-47 measurements on cdr_tdc.sp, before subtracting limits:
    // .meas tran setup_gap TRIG v(data) VAL=0.5 RISE=3 TARG v(pilot) VAL=0.5 RISE=4
    // .meas tran hold_gap TRIG v(pilot) VAL=0.5 RISE=1 TARG v(data) VAL=0.5 RISE=1
    let spice_gaps_ps = [39.607, 0.205];
    let mut baseline = None;
    for (id, threads, options) in [
        ("cold", "1", &[][..]),
        (
            "save",
            "20",
            &["--save-at", "81ps", "--save-state", "cut"][..],
        ),
        ("resume", "20", &["--restart", "cut"][..]),
        (
            "noise",
            "1",
            &["--noise-fmax", "50gig", "--noise-seed", "7"][..],
        ),
    ] {
        let args = [&["--tick", "10fs", "--threads", threads][..], options].concat();
        let out = b.recording("cdr.sp", "cdr_tdc", id, &args);
        let got = margins(&out);
        for (actual, expected_ps) in got.into_iter().zip([
            spice_gaps_ps[0] - 1.,
            spice_gaps_ps[1] - 0.3,
            40. - 0.39 - 1.,
            0.2 - 0.3,
        ]) {
            assert!((actual / 1e-12 - expected_ps).abs() < 1e-5, "{id}: {got:?}");
        }
        if id != "noise" {
            assert_eq!(*baseline.get_or_insert(got), got);
        }
    }
}

#[test]
fn timing_checks_half_tick_and_differential_rc() {
    let b = Bench::new();
    let deck = "RC differential timing
Vdd vdd 0 1
Vref ref 0 PWL(0 0 28p 0.7)
Vclk clk ref PULSE(0 1 10p 1p 1p 1p 8p)
Vin in ref PWL(0 0 8p 0 9p 1)
R1 in data 100
C1 data ref 50f
.tran 0.05p 28p 0 0.05p
.end";
    b.put("rc.sp", deck);
    let inputs = r#""settings":{"ref_node":"ref","vdiff_low":0.4,"vdiff_high":0.5},
        "ports":{"a2d":[{"port":"clk","node":"clk"},{"port":"data","node":"data"}]}"#;
    b.put(
        "map.json",
        &format!(
            r#"{{"schema_version":3,"structure":{{"sample_ps":4,{inputs}}},{}}}"#,
            timing_map("data", "clk")
        ),
    );
    b.put("dut.sv", "`timescale 1fs/1fs\nmodule dut(input clk,data); always @(posedge clk) $display(\"CLK %0d\",$time); always @(posedge data) $display(\"DATA %0d\",$time); endmodule");
    // The settled response to a unit ramp of width 1 ps has remaining
    // error tau * expm1(1/tau) * exp(-(t-8)/tau), with tau in ps.
    let cross = 8. + 5. * (10. * 0.2_f64.exp_m1()).ln();
    for (mode, clock_fs, data_fs) in [("sampled", 12000, 12000), ("event", 11000, 12000)] {
        let out = b.recording("rc.sp", "dut", mode, &["--mode", mode]);
        assert!(
            out.lines().any(|s| s == format!("CLK {clock_fs}"))
                && out.lines().any(|s| s == format!("DATA {data_fs}")),
            "{out}"
        );
        let [setup, hold, _, wire_hold] = margins(&out);
        assert!(
            (setup / 1e-12 - (18.5 - cross - 1.)).abs() < 0.001
                && (hold / 1e-12 - (cross - 5. * 1.2_f64.ln() - 10.5 - 0.3)).abs() < 0.001,
            "{out}"
        );
        assert!((wire_hold / 1e-12 - ((data_fs - clock_fs) as f64 / 1000. - 0.3)).abs() < 1e-12);
    }
}

#[cfg(unix)]
#[test]
fn one_fs_enforces_exclusive_precision_limit_in_both_modes() {
    for mode in ["event", "sampled"] {
        let b = Bench::new();
        b.put("dut.sv", "module sar(output q); assign q = 1; endmodule");
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"sample_ps":3000000000000,"ports":{"d2a":[{"node":"p","port":"q"}]}}}"#,
        );
        let limit = 1u64 << 51;
        for stop in [limit, limit + 1, limit - 1] {
            b.put(
                "long.sp",
                &format!("range\nVdd vdd 0 1\nRp p 0 1k\n.tran 1 {stop}f\n.end"),
            );
            let out = b.cosim(
                "long.sp",
                &[
                    "--mode",
                    mode,
                    "--tick",
                    "1fs",
                    "--sync",
                    "auto",
                    "--wave-out",
                    mode,
                ],
            );
            if stop < limit {
                success(out);
                let mut reader = b.wave(mode);
                assert_eq!(
                    *column(&mut reader, "time_s").last().unwrap(),
                    stop as f64 * 1e-15
                );
            } else {
                let err = String::from_utf8_lossy(&out.stderr);
                assert!(!out.status.success() && err.contains("2^51 fs"), "{err}");
                assert!(!b.0.join(mode).exists());
            }
        }
    }
}

#[cfg(unix)]
#[test]
fn one_fs_adjacent_edges_across_timer_carry_and_five_us_stop() {
    let b = Bench::new();
    b.put(
        "long.sp",
        "carry\nVdd vdd 0 1\nRp p 0 1k\n.tran 1u 5u\n.end",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"node":"p","port":"q"}]}}}"#,
    );
    b.put(
        "dut.sv",
        "`timescale 1fs/1fs
module sar(output reg q = 0);
    initial begin
        #(64'd4294967295) q <= 1;
        #1 q <= 0;
        #1 q <= 1;
        #(64'd705032703) q <= 0;
    end
endmodule",
    );
    let mut first = None;
    for (backend, bin) in super::vpi::peers() {
        let vcd = format!("{backend}.vcd");
        b.recording(
            "long.sp",
            "sar",
            backend,
            &[
                "--tick",
                "1fs",
                "--sync",
                "auto",
                "--digital-backend",
                backend,
                "--digital-bin",
                bin.to_str().unwrap(),
                "--vcd-out",
                &vcd,
            ],
        );
        let log = String::from_utf8(b.bytes(&format!("{backend}.events"))).unwrap();
        let vcd = String::from_utf8(b.bytes(&vcd)).unwrap();
        for (fs, bit) in [
            (4294967295u64, 1),
            (4294967296, 0),
            (4294967297, 1),
            (5000000000, 0),
        ] {
            assert!(
                log.lines()
                    .any(|s| s == format!("{fs}.0000000000000000\td2a\tq\t{bit}")),
                "{log}"
            );
            assert!(vcd.lines().any(|s| s == format!("#{fs}")));
        }
        let trace = (log, vcd, b.bytes(&format!("{backend}.zwf")));
        assert!(first.get_or_insert_with(|| trace.clone()) == &trace);
    }
}

// Independent crossing times from the linear sources in cdr50/loop.sp.
// Count in hundredths of a femtosecond to avoid subtracting large f64 times.
#[cfg(unix)]
fn cdr_metrics(stdout: &str, fs: u64) -> (f64, f64) {
    let samples = tdc_samples(stdout);
    assert_eq!(samples.len(), 100);
    let mut squared = 0.;
    for (n, (clock, delay)) in (1..).zip(samples) {
        let base = 4_294_927_000 + n * 20_000;
        // The previous pilot was early at UI 2 mod 4. The returned clock
        // takes one tick to reach SV after settling the resistive load.
        assert_eq!(clock, base - if n % 4 == 3 { fs } else { 0 });
        let data = (base + 1500) * 100 + 5 + 10 * n;
        let measured = 100 * (clock + delay);
        assert_eq!(measured, data.div_ceil(100 * fs) * (100 * fs));
        squared += ((measured - data) as f64 / 100.).powi(2);
    }
    let scalar = |name: &str| {
        stdout
            .lines()
            .find_map(|s| s.strip_prefix(name))
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    assert_eq!(scalar("jitter_edges = "), 100.);
    let tie = scalar("jitter_tie_rms_s = ") * 1e15;
    // A quarter of the recovered edges move by one tick relative to UI 1.
    assert!((tie - fs as f64 / 2.).abs() < 1e-6, "{tie}");
    ((squared / 100.).sqrt(), tie)
}

#[cfg(unix)]
#[test]
fn cdr_tdc_50ghz_closed_loop_rms_and_cross_backend_restore() {
    let peers = super::vpi::peers();
    let run = |fs| {
        let b = Bench::new();
        b.put("dut.sv", include_str!("../../examples/cdr50/loop.sv"));
        b.put("loop.sp", include_str!("../../examples/cdr50/loop.sp"));
        b.put("map.json", include_str!("../../examples/cdr50/loop.json"));
        let tick = format!("{fs}fs");
        let mut reference = None;
        let mut metrics = None;
        for threads in ["1", "20"] {
            for (i, writer) in peers.iter().enumerate() {
                let reader = &peers[(i + 1) % peers.len()];
                let image = format!("{}-{threads}.ckp", writer.0);
                let mut prefix = String::new();
                for (peer, sync, checkpoint) in [
                    (
                        writer,
                        "auto",
                        &["--save-at", "4294967ps", "--save-state", &image][..],
                    ),
                    (reader, "vpi", &["--restart", &image][..]),
                ] {
                    let id = format!("{image}-{sync}");
                    let wave = format!("{id}.zwf");
                    let log = format!("{id}.events");
                    let vcd = format!("{id}.vcd");
                    let opts = [
                        "--tick",
                        &tick,
                        "--sync",
                        sync,
                        "--threads",
                        threads,
                        "--digital-backend",
                        peer.0,
                        "--digital-bin",
                        peer.1.to_str().unwrap(),
                        "--wave-out",
                        &wave,
                        "--event-log",
                        &log,
                        "--vcd-out",
                        &vcd,
                    ];
                    let out = b.cosim_top("loop.sp", "cdr50", &[&opts[..], checkpoint].concat());
                    let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
                    let stdout = success(out);
                    // Only UI 1 reported before the cut. Retain that reading
                    // from the writer and require exactly the suffix on restore.
                    let samples = tdc_samples(&stdout);
                    let stdout = if sync == "auto" {
                        assert!(
                            stderr.contains("saved cosim checkpoint at 4294967 ps"),
                            "{stderr}"
                        );
                        assert!(b.bytes(&image).starts_with(b"ZAMSCOSIMCKP4sync=vpi\n"));
                        let (clock, delay) = samples[0];
                        assert!(clock + delay <= 4_294_967_000);
                        prefix = format!("TDC {clock} {delay}\n");
                        stdout
                    } else {
                        assert_eq!(samples.len(), 99);
                        assert!(samples.iter().all(|(t, d)| t + d > 4_294_967_000));
                        prefix.clone() + &stdout
                    };
                    let events = b.bytes(&log);
                    assert!(events.starts_with(format!("#tick_fs={fs}\n").as_bytes()));
                    let result = cdr_metrics(&stdout, fs);
                    assert_eq!(*metrics.get_or_insert(result), result);
                    let report = stdout
                        .lines()
                        .filter(|s| {
                            s.starts_with("jitter_")
                                || s.starts_with("TDC ")
                                || s.contains("_hash=")
                        })
                        .collect::<Vec<_>>()
                        .join("\n");
                    let trace = (report, events, b.bytes(&wave), b.bytes(&vcd));
                    assert!(
                        reference.get_or_insert_with(|| trace.clone()) == &trace,
                        "{tick} {id}"
                    );
                }
            }
        }
        metrics.unwrap()
    };
    let (coarse, coarse_tie) = run(10);
    let (fine, fine_tie) = run(1);
    println!("10fs -> 1fs: TDC RMS {coarse:.6} -> {fine:.6} fs, TIE RMS {coarse_tie:.6} -> {fine_tie:.6} fs");
    assert!((coarse - 5.773).abs() < 0.001 && fine <= 0.7);
    assert!(fine_tie * 2. <= coarse_tie);
}

#[test]
fn coincident_edges_count_for_both_margins_and_inclusive_jitter_window() {
    let b = Bench::new();
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs\nmodule dut(input data, clk); endmodule",
    );
    b.put("edges.sp", "Timing and jitter
Vdd vdd 0 1
Vd d 0 PWL(0 0 10p 0 22p 1 30p 1 40p 0 50p 0 62p 1 70p 1 80p 0 90p 0 102p 1 110p 1 120p 0 130p 0 142p 1)
Vc c 0 PWL(0 0 12p 0 20p 1)
.tran 1p 150p
.end");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"settings":{"low_ratio":0.25,"high_ratio":0.5},"ports":{
        "a2d":[{"port":"data","node":"d"},{"port":"clk","node":"c"}]}},"checks":{
        "setup_hold":[{"name":"io","data":"data","clock":"clk","report_only":true,"setup_ps":1,"hold_ps":1}]},"report":{
        "jitter":{"node":"d","threshold_v":0.5,"period_ps":40,"start_ps":16,"stop_ps":136}}}"#,
    );
    let report = b.recording("edges.sp", "dut", "edges", &["--wave-grid", "uniform"]);
    for domain in ["physical", "wire"] {
        assert!(
            report.contains(&format!("timing_io_{domain}_setup_slack_s = unresolved")),
            "{report}"
        );
        let hold = report
            .split_once(&format!("timing_io_{domain}_hold_slack_s = "))
            .unwrap()
            .1
            .lines()
            .next()
            .unwrap()
            .parse::<f64>()
            .unwrap();
        assert!((hold + 1e-12).abs() < 1e-25, "{report}");
    }
    let count = report
        .lines()
        .find_map(|s| s.strip_prefix("jitter_edges = "))
        .unwrap();
    assert_eq!(count.parse::<f64>().unwrap(), 4., "{report}");
}
