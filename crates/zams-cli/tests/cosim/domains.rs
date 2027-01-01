use super::{column, success, Bench};

#[test]
fn live_rail_divider_uses_one_split_pad_load_and_pin_overrides() {
    let b = Bench::new();
    b.put(
        "dut.sv",
        "module sar(output o, en, input i, diff); assign o = 1; assign en = 1; endmodule",
    );
    b.put("dut.sp", "loaded divider\nVlo low 0 0.75\nVss ss 0 0.2\nVhi raw 0 1.8\nRrail raw hi 20\nRpad p ss 1e12\n.tran 1p 10p\n.end");
    b.put("map.json", r#"{"schema_version":3,"structure":{ "rules":{"output":{"rhi":100,"domain":"low"},"differential":{"vdiff_low":0.1,"vdiff_high":0.3,"domain":"low"}},
        "domains":{"high":{"vdd":"hi","vss":"ss"},"low":{"vdd":"low","vss":"0"}}
    ,"settings":{
        "rhi":50},"ports":{
        "io":[{"out":"o","oe":"en","in":"i","node":"p","rule":"output","domain":"high",
               "rhi":80,"pull_down_ohm":220}],
        "a2d":[{"port":"diff","node":"p","ref_node":"low","rule":"differential","vdiff_high":0.2}]}}}"#);
    success(b.cosim("dut.sp", &["--wave-grid", "uniform"]));
    let mut w = b.wave("cosim.zwf");
    let r = 1. / (1. / 220. + 1e-12);
    let current = (1.8 - 0.2) / (20. + 80. + r);
    for (node, expected) in [("v(hi)", 1.8 - 20. * current), ("v(p)", 0.2 + r * current)] {
        for v in column(&mut w, node) {
            assert!((v - expected).abs() < 1e-8, "{node}: {v} vs {expected}");
        }
    }
    assert_eq!(column(&mut w, "d(diff)"), vec![1.; 11]);
}

#[test]
fn receiver_dwell_uvlo_and_differential_follow_independent_live_nodes() {
    let b = Bench::new();
    b.put("dut.sv", "module sar(input dwell, valid, diff); endmodule");
    b.put("dut.sp", "moving thresholds\nVdd dd 0 PWL(0 1 10p 1 12p 0.1 15p 0.1 17p 1)\nVp p 0 PWL(0 0 1p 1 2p 0 3p 0.5 5p 0.5 6p 1)\nVref n 0 PWL(0 0 7p 0 8p 1.3 17p 1.3 18p 0)\n.tran 0.2p 20p\n.end");
    b.put("map.json", r#"{"schema_version":3,"structure":{
       "domains":{"supply":{"vdd":"dd","vss":"0"}},
       "rules":{"sense":{"domain":"supply","low_ratio":0.25,"high_ratio":0.75,"x_policy":"x","tx_x_ps":0.625}},"ports":{
       "a2d":[{"port":"dwell","node":"p","rule":"sense"},
              {"port":"valid","node":"dd","domain":"supply","min_span_v":0.4},
              {"port":"diff","node":"p","domain":"supply","ref_node":"n","vdiff_low":-0.1,"vdiff_high":0.1}]}}}"#);
    success(b.cosim("dut.sp", &["--wave-grid", "adaptive"]));
    let log = String::from_utf8(b.bytes("cosim.events")).unwrap();
    let mut mesh = b.wave("cosim.zwf");
    let times = column(&mut mesh, "time_s");
    let mut check = |port: &str, expected: &[(f64, &str)]| {
        let events: Vec<_> = log
            .lines()
            .filter_map(|line| {
                let fields: Vec<_> = line.split('\t').collect();
                let (ps, fraction) = fields[0].split_once('.')?;
                let time = ps.parse::<f64>().unwrap()
                    + u64::from_str_radix(fraction, 16).unwrap() as f64 * 2f64.powi(-64);
                (fields[2] == port).then_some((time, fields[3]))
            })
            .collect();
        assert_eq!(events.len(), expected.len(), "{port} {events:?}");
        let samples = column(&mut mesh, &format!("d({port})"));
        for (&time, bit) in times.iter().zip(samples) {
            let last = events.iter().rfind(|(t, _)| t * 1e-12 <= time).unwrap().1;
            let level = match last {
                "0" => 0.,
                "1" => 1.,
                "x" => 2.,
                _ => unreachable!(),
            };
            assert_eq!(level, bit, "{port} at {time:e}");
        }
        for ((time, bit), (at, value)) in events.iter().zip(expected) {
            assert!(
                (time - at).abs() < 1e-8 && bit == value,
                "{port} {events:?}"
            );
        }
    };
    check(
        "dwell",
        &[
            (0., "0"),
            (0.75, "1"),
            (1.75, "0"),
            (3.125, "x"),
            (5.5, "1"),
        ],
    );
    check(
        "valid",
        &[
            (0., "1"),
            (10. + 2. * 0.6 / 0.9, "x"),
            (15. + 2. * 0.3 / 0.9, "1"),
        ],
    );
    check(
        "diff",
        &[
            (0., "x"),
            (0.1, "1"),
            (7. + 1.1 / 1.3, "0"),
            (17. + 0.4 / 1.3, "1"),
        ],
    );
}

#[test]
fn rejects_conflicting_loads_invalid_parameters_and_unrelated_driven_rails() {
    let b = Bench::new();
    b.put("dut.sv", "module sar(output o, input i); endmodule");
    b.put(
        "dut.sp",
        "rails\nVdd vdd 0 1\nVlo lo 0 0.8\nRp p 0 1k\n.tran 1p 10p\n.end",
    );
    for (extra, error) in [
        (r#""d2a":[{"port":"o","node":"LO"}]"#, "supply rail"),
        (
            r#""d2a":[{"port":"o","node":"p","rule":"absent"}]"#,
            "unknown rule",
        ),
        (
            r#""a2d":[{"port":"i","node":"p","domain":"absent"}]"#,
            "unknown domain",
        ),
        (r#""a2d":[{"port":"i","node":"p","vdd":"GND"}]"#, "distinct"),
        (
            r#""a2d":[{"port":"i","node":"p","c_pad_f":-1}]"#,
            "nonnegative",
        ),
        (
            r#""a2d":[{"port":"i","node":"p","vdiff_low":0}]"#,
            "differential",
        ),
        (
            r#""d2a":[{"port":"o","node":"p","trise_ps":1e999}]"#,
            "finite",
        ),
        (
            r#""d2a":[{"port":"o","node":"p","pull_up_ohm":0}]"#,
            "resistance",
        ),
        (
            r#""a2d":[{"port":"i","node":"p","c_pad_f":1e-14}],"d2a":[{"port":"o","node":"P","pull_up_ohm":100}]"#,
            "duplicate map load owner",
        ),
    ] {
        b.put(
            "map.json",
            &format!(r#"{{"schema_version":3,"structure":{{"domains":{{"core":{{"vdd":"lo","vss":"0"}}}},"ports":{{{extra}}}}}}}"#),
        );
        let out = b.cosim("dut.sp", &[]);
        assert!(
            !out.status.success() && String::from_utf8_lossy(&out.stderr).contains(error),
            "{extra}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
    }
}

#[test]
fn adaptive_checks_interior_validation_grid_and_fractional_source_corners() {
    let b = Bench::new();
    b.put("dut.sv", "module sar(input sense); endmodule");
    let check = |law: &str, invalid_at_ps: fn(f64) -> bool| {
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"sample_ps":10,"ports":{"a2d":[{"port":"sense","node":"vdd"}]}}}"#,
        );
        b.put("dut.sp", &format!("interior resistance\nVdd vdd 0 1\nVctrl ctrl 0 PWL(0 1 4.5p -1 8p 1)\nRbad vdd 0 {law}\n.tran 1p 20p\n.end"));
        let out = b.cosim("dut.sp", &["--wave-grid", "adaptive"]);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && err.contains("rbad: behavioral resistance"),
            "{err}"
        );
        let (_, time) = err.trim().rsplit_once(" at t=").unwrap();
        let ps = time.parse::<f64>().unwrap() * 1e12;
        assert!(invalid_at_ps(ps), "{law}: {err}");
    };
    check("r='(time/1p-4)^2-0.25'", |ps| (ps - 4.).abs() <= 0.5);
    // Positive endpoints and midpoint. The minimum is off the output grid.
    check("r='(time/1p-4)^2-1e-6'", |ps| (ps - 4.).abs() <= 0.001);
    // The continuous law reaches zero only at the fractional PWL corner.
    check("r='1k*(v(ctrl)+1)'", |ps| (ps - 4.5).abs() <= 1e-8);
    // The switch can land before the corner. The last 1 uV of the 4.5 ps
    // fall and the first 1 uV of the 3.5 ps rise are below threshold.
    check("r='if(v(ctrl)<-0.999999,-1,1k)'", |ps| {
        4.5 - 4.5 * 0.5e-6 < ps && ps < 4.5 + 3.5 * 0.5e-6
    });
}

#[test]
fn behavioral_resistance_ignores_the_preempted_end_of_a_dense_step() {
    let b = Bench::new();
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs\nmodule sar(output reg drive=0); initial #4 drive=1; endmodule",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"sample_ps":10,"ports":{"d2a":[{"port":"drive","node":"pad"}]}}}"#,
    );
    // The low drive makes Rbad negative after 4.1 ps. The arrival at 4 ps
    // cuts the outstanding step and changes the load for the remaining time.
    b.put("dut.sp", "preempted load\nVdd vdd 0 1\nRpull pad 0 1k\nRbad vdd 0 r='if(v(pad)>0.5,1k,4.1-time/1p)'\n.tran 2p 10p\n.end");
    success(b.cosim("dut.sp", &[]));
    b.put(
        "dut.sv",
        "module sar(output drive); assign drive=0; endmodule",
    );
    let out = b.cosim(
        "dut.sp",
        &["--wave-out", "low.zwf", "--event-log", "low.events"],
    );
    assert!(
        !out.status.success()
            && String::from_utf8_lossy(&out.stderr).contains("rbad: behavioral resistance")
    );
}

#[test]
fn pulse_corner_at_a_dut_edge_preserves_the_exchange() {
    let b = Bench::new();
    b.put(
        "dut.sv",
        "`timescale 1ps/1ps\nmodule sar(input logic b, output logic q); assign q = b; endmodule",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"settings":{"vdd":"vdd"},"ports":{
            "a2d":[{"port":"b","node":"b"}],"d2a":[{"port":"q","node":"q"}]}}}"#,
    );
    // The start of Va's third period is one binary64 step after the
    // end of Vb's ramp. The DUT drives q low at that same 187 ps edge.
    let run = |source: &str, step: &str| {
        b.put(
            "dut.sp",
            &format!(
                "independent pulse clocks
Vdd vdd 0 1
{source}
Vb b 0 PULSE(1 0 12p 1p 1p 38p 87p)
Cq q 0 1f
.tran 1p 200p
.end"
            ),
        );
        success(b.cosim(
            "dut.sp",
            &[
                "--digital-backend",
                "icarus",
                "--max-step",
                step,
                "--wave-grid",
                "adaptive",
            ],
        ));
        b.bytes("cosim.events")
    };
    let reference = run("", "1p");
    for step in ["1p", "0.5p"] {
        assert_eq!(run("Va a 0 PULSE(1 0 33p 1p 1p 29p 77p)", step), reference);
        let mut wave = b.wave("cosim.zwf");
        let times = column(&mut wave, "time_s");
        let i = times.iter().position(|&t| t == 187e-12).unwrap();
        assert_eq!(column(&mut wave, "d(q)")[i..=i + 1], [1., 0.]);
        assert_eq!(column(&mut wave, "v(b)")[i], 0.);
        assert!(times[i + 2] > 187e-12_f64.next_up());
        assert!(column(&mut wave, "v(q)").last().unwrap().abs() < 1e-6);
    }
}

#[test]
fn adaptive_vcd_orders_fractional_threshold_and_whole_ps_exchange() {
    let b = Bench::new();
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs\nmodule sar(output reg o=0, input i); initial #11 o=1; endmodule",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"i","node":"p","high_ratio":0.59}],"d2a":[{"port":"o","node":"q"}]}}}"#,
    );
    // At the 590 fs corner the fixed-point time reconstructs slightly earlier
    // from the mesh row's seconds. The exchange at 11 ps owns its settled row.
    b.put("dut.sp", "mesh\nVdd vdd 0 1\nVp p 0 PWL(0 0 5.9e-13 0.59 1p 1 11.000000000000002p 1 12p 0)\nRq q 0 1k\n.tran 0.1p 16p\n.end");
    success(b.cosim(
        "dut.sp",
        &["--wave-grid", "adaptive", "--vcd-out", "mesh.vcd"],
    ));
    let mut wave = b.wave("cosim.zwf");
    let times = column(&mut wave, "time_s");
    let corner = times
        .iter()
        .position(|&t| (t - 5.9e-13).abs() < 1e-27)
        .unwrap();
    assert_eq!(column(&mut wave, "d(i)")[corner..=corner + 1], [0., 1.]);
    let boundary = 11. * 1e-12;
    let i = times.iter().position(|&t| t == boundary).unwrap();
    assert!(times[i - 1] < boundary && boundary < times[i + 2]);
    assert_eq!(times[i + 1], boundary);
    assert_eq!(column(&mut wave, "d(o)")[i..=i + 1], [0., 1.]);
    let vcd = String::from_utf8(b.bytes("mesh.vcd")).unwrap();
    for stamp in ["#590", "#11000", "#16000"] {
        assert_eq!(vcd.lines().filter(|&line| line == stamp).count(), 1);
    }
}

#[test]
fn adaptive_drive_edge_matches_deck_measurements_and_survives_restore() {
    let b = Bench::new();
    let deck = include_str!("../../../../tests/fixtures/issues/1345/d.sp");
    b.put("dut.sp", deck);
    b.put(
        "dut.sv",
        include_str!("../../../../tests/fixtures/issues/1345/d.sv"),
    );
    b.put(
        "map.json",
        include_str!("../../../../tests/fixtures/issues/1345/m.json"),
    );
    let run = |extra: &[&str]| {
        success(b.cosim_top(
            "dut.sp",
            "dut",
            &[&["--digital-backend", "icarus"][..], extra].concat(),
        ))
    };
    let report = run(&[
        "--probe",
        "t1,a",
        "--vcd-out",
        "edge.vcd",
        "--fst-out",
        "edge.fst",
        "--save-at",
        "1000000ps",
        "--save-state",
        "cut",
    ]);
    let wave = "cosim.zwf";
    let edge = |probe: &str| {
        let csv = success(b.run(&["wave", "find", wave, "--probe", probe, "--cross", "0.5"]));
        let rows: Vec<_> = csv.lines().skip(1).collect();
        assert_eq!(rows.len(), 1, "{csv}");
        assert_eq!(
            rows[0].split(',').nth(1).unwrap().parse::<f64>().unwrap(),
            1e-6
        );
    };
    edge("v(ck)");
    edge("d(ck)");
    check_measurement(&b, &report, "t1", "when v(ck)=0.5 rise=1", 1e-6);
    check_measurement(&b, &report, "a", "avg v(ck)", 500. / 1001.);
    let saved = b.bytes(wave);
    run(&["--restart", "cut"]);
    assert_eq!(b.bytes(wave), saved);

    // The logic still steps when a capacitor holds the analog voltage.
    b.put("dut.sp", &deck.replace(".tran", "C1 ck 0 10f\n.tran"));
    run(&[]);
    edge("d(ck)");
    let mut w = b.wave(wave);
    let times = column(&mut w, "time_s");
    let i = times.partition_point(|&t| t < 1e-6);
    assert_eq!(times[i..=i + 1], [1e-6, 1e-6]);
    assert_eq!(column(&mut w, "v(ck)")[i..=i + 1], [0., 0.]);
}

#[test]
fn vcd_checks_both_sides_of_an_edge_across_wave_blocks() {
    let b = Bench::new();
    let file = std::fs::File::create(b.0.join("pair.zwf")).unwrap();
    let mut writer = zams_cli::zwf::Writer::new(file, &["time_s".into(), "d(ck)".into()]).unwrap();
    for tick in 0..8192 {
        writer.row(&[f64::from(tick) * 1e-12, 0.]).unwrap();
    }
    writer.row(&[8191. * 1e-12, 1.]).unwrap();
    writer.finish().unwrap();
    assert_eq!(b.wave("pair.zwf").block_end(0), 8192);
    let export = |edge| {
        b.put(
            "pair.events",
            &format!("0.0000000000000000\td2a\tck\t0\n{edge}.0000000000000000\td2a\tck\t1\n"),
        );
        b.run(&[
            "wave",
            "export",
            "pair.zwf",
            "--format",
            "vcd",
            "--events",
            "pair.events",
        ])
    };
    let vcd = success(export(8191));
    assert_eq!(vcd.lines().filter(|&s| s == "#8191000").count(), 1);
    for edge in [8190, 8192] {
        let out = export(edge);
        assert!(!out.status.success());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("event log disagrees"),
            "{out:?}"
        );
    }
}

#[test]
fn drive_rewind_records_the_clipped_rc_polynomial_and_preceding_latches() {
    let b = Bench::new();
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"sample_ps":1,"ports":{"d2a":[{"port":"drive","node":"pad"}]}},"observe":{"probes":["out"]}}"#,
    );
    let run = |name: &str, corner: &str, toggle: &str| {
        b.put("dut.sp", &format!("RC ramp\nVdd vdd 0 1\nRpad pad 0 1k\nVr in 0 PWL(0 0 {corner} 64p 1)\nR1 in out 100\nC1 out 0 200f\n.option method=be reltol=0.1 vntol=0.01\n.tran 100p 64p 0 8p\n.end"));
        b.put("dut.sv", &format!("`timescale 1ps/1fs\nmodule sar(output reg drive=0); initial #13 drive={toggle}; endmodule"));
        let file = format!("{name}.zwf");
        success(b.cosim(
            "dut.sp",
            &[
                "--wave-grid",
                "uniform",
                "--wave-out",
                &file,
                "--event-log",
                &format!("{name}.events"),
            ],
        ));
        let mut wave = b.wave(&file);
        (column(&mut wave, "v(out)"), column(&mut wave, "d(drive)"))
    };
    // An explicit collinear source corner forces an independent solve to end at 13 ps.
    let (reference, _) = run("corner", "13p 0.203125", "0");
    let (natural, _) = run("natural", "", "0");
    let (driven, bits) = run("driven", "", "1");
    assert!(
        (reference[12] - natural[12]).abs() > 1e-8,
        "reference={} natural={}",
        reference[12],
        natural[12]
    );
    assert!(
        (driven[12] - reference[12]).abs() < 1e-12,
        "driven={} reference={}",
        driven[12],
        reference[12]
    );
    assert_eq!(&bits[12..=13], &[0., 1.]);
}

#[test]
fn both_grids_reject_a_negative_cubic_between_drive_ticks() {
    let b = Bench::new();
    b.put("dut.sv", "module sar(input sense); endmodule");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"sample_ps":10,"ports":{"a2d":[{"port":"sense","node":"vdd"}]}}}"#,
    );
    for law in [
        "1+32*v(x)*(v(x)-0.5)*(v(x)-1)",
        "if(v(x)>0.60 && v(x)<0.61,-1,1)",
        "-20+120000*(v(x)-3/28)^2*((v(x)-1)^2+0.001)",
    ] {
        b.put(
            "dut.sp",
            &format!(
                "resistance pocket
Vdd vdd 0 1
Vctrl x 0 PWL(0 0 1p 1)
Rbad vdd 0 r='{law}'
.tran 100p 20p
.end"
            ),
        );
        for grid in ["uniform", "adaptive"] {
            let out = b.cosim("dut.sp", &["--wave-grid", grid]);
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(
                !out.status.success()
                    && err.contains("rbad: behavioral resistance must be finite and positive"),
                "{grid}: {law}: {err}"
            );
        }
    }
}

fn check_measurement(b: &Bench, report: &str, name: &str, spec: &str, expected: f64) {
    let card = format!(".meas tran {name} {spec}");
    let out = success(b.run(&["wave", "meas", "cosim.zwf", "--meas", &card]));
    let replay = super::json::parse(&out)["measurements"][name].number();
    let live = report
        .lines()
        .find_map(|s| s.strip_prefix(&format!("{name} = ")))
        .unwrap()
        .parse::<f64>()
        .unwrap();
    assert!(
        (live - replay).abs() <= 1e-12 * expected,
        "{card}: live {live} vs replay {replay}"
    );
    for value in [live, replay] {
        assert!(
            (value - expected).abs() <= 1e-12 * expected,
            "{card}: {value} vs {expected}"
        );
    }
}

#[test]
fn issue_1932_adaptive_records_both_limits_of_internal_switch_and_source_steps() {
    let b = Bench::new();
    b.put("dut.sv", "module sar(input logic c); endmodule");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"settings":{"vdd":"v"},
        "ports":{"a2d":[{"port":"c","node":"k"}]}}}"#,
    );
    b.put(
        "dut.sp",
        "internal jumps away from DUT crossings
V1 a 0 PWL(0 0 500n 0 500n 1 1u 1)
R1 a 0 1k
V2 c 0 PWL(0 0 1u 1)
Vv v 0 1
S1 v o c 0 sm
Ro o 0 1k
.model sm sw vt=0.7 vh=0 ron=1 roff=1meg
Vk k 0 PULSE(0 1 100n 1n 1n 300n 2u)
Rk k 0 1k
.save v(a) v(o)
.tran 100n 1u
.meas tran sw WHEN v(o)=0.5 RISE=1
.meas tran av AVG v(o)
.meas tran st WHEN v(a)=0.5 RISE=1
.end",
    );
    let report = b.deterministic_recording(&["--vcd-out", "mesh.vcd"]);
    check_measurement(&b, &report, "sw", "when v(o)=0.5 rise=1", 700e-9);
    check_measurement(&b, &report, "st", "when v(a)=0.5 rise=1", 500e-9);
    check_measurement(&b, &report, "av", "avg v(o)", (0.7 + 0.3 * 1000.) / 1001.);
    let mut wave = b.wave("cosim.zwf");
    let times = column(&mut wave, "time_s");
    for (signal, at) in [("v(a)", 500e-9), ("v(o)", 700e-9)] {
        let i = times.iter().position(|t| (t - at).abs() < 1e-18).unwrap();
        assert_eq!(times[i], times[i + 1]);
        assert!(times[i - 1] < times[i] && times[i + 1] < times[i + 2]);
        let v = column(&mut wave, signal);
        assert!(v[i] < 0.01 && v[i + 1] > 0.99);
    }
}

#[test]
fn issue_1933_wave_meas_uses_the_effective_cosim_temperature() {
    let b = Bench::new();
    b.put("dut.sv", "module sar(input logic c); endmodule");
    b.put("map.json", r#"{"schema_version":3,"structure":{"settings":{"vdd":"a"},"sample_ps":10000,
        "ports":{"a2d":[{"port":"c","node":"a","vdiff_low":0.4,"vdiff_high":0.6,"ref_node":"0"}]}}}"#);
    let spec = "when v(a)={temper/100}";
    for (setting, args, temp) in [
        (".temp 60", &[][..], Some(60.)),
        (".options temp=60", &["--wave-grid", "uniform"], Some(60.)),
        ("", &["--temp", "60"], Some(60.)),
        (".temp 60", &["--temp", "85"], Some(85.)),
        ("", &[], None),
    ] {
        b.put(
            "dut.sp",
            &format!(
                "temperature-dependent trip
V1 a 0 PWL(0 0 1u 1)
R1 a 0 1k
.tran 10n 1u
.meas tran trip {spec}
{setting}
.end"
            ),
        );
        let report = b.deterministic_recording(args);
        check_measurement(&b, &report, "trip", spec, temp.unwrap_or(27.) * 1e-8);
        let mut wave = b.wave("cosim.zwf");
        assert_eq!(wave.time_column().unwrap(), usize::from(temp.is_some()));
        if let Some(t) = temp {
            assert!(column(&mut wave, "temp").iter().all(|&x| x == t));
        }
    }
}

#[test]
fn coincident_fractional_island_jumps_survive_temperature_and_checkpoint_replay() {
    let b = Bench::new();
    b.put("dut.sv", "module sar(input a, b); endmodule");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"islands":{"left":"dut.sp","right":"other.sp"},
        "ports":{"a2d":[{"port":"a","island":"left","node":"a"},
                        {"port":"b","island":"right","node":"vdd"}]}}}"#,
    );
    for (path, step, temp) in [("dut.sp", "1p", 60), ("other.sp", "2p", 85)] {
        b.put(
            path,
            &format!(
                "island
Vdd vdd 0 1
Va a 0 PWL(0 0 4.5p 0 4.5p 1 10p 1)
Ra a 0 1k
.save v(a)
.temp {temp}
.tran {step} 10p
.end"
            ),
        );
    }
    let run = |extra: &[&str]| {
        success(b.cosim(
            "dut.sp",
            &[&["--digital-backend", "icarus"][..], extra].concat(),
        ))
    };
    run(&[
        "--vcd-out",
        "islands.vcd",
        "--save-at",
        "10ps",
        "--save-state",
        "state",
    ]);
    let mut wave = b.wave("cosim.zwf");
    let times = column(&mut wave, "time_s");
    let pairs: Vec<_> = times
        .windows(2)
        .enumerate()
        .filter(|(_, t)| t[0] == t[1])
        .collect();
    assert_eq!(pairs.len(), 1, "{times:?}");
    let (i, pair) = pairs[0];
    assert!((pair[0] - 4.5e-12).abs() < 1e-24);
    assert_eq!(column(&mut wave, "d(a)")[i..=i + 1], [0., 1.]);
    for (island, temp) in [("left", 60.), ("right", 85.)] {
        assert_eq!(
            column(&mut wave, &format!("v({island}.a)"))[i..=i + 1],
            [0., 1.]
        );
        assert!(column(&mut wave, &format!("temp({island})"))
            .iter()
            .all(|&t| t == temp));
    }
    let out = b.run(&[
        "wave",
        "meas",
        "cosim.zwf",
        "--meas",
        ".meas tran trip when v(left.a)={temper/100}",
    ]);
    assert!(!out.status.success());
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("common operating temperature"),
        "{out:?}"
    );
    drop(wave);
    let saved = b.bytes("cosim.zwf");
    run(&["--restart", "state"]);
    assert!(b.bytes("cosim.zwf") == saved);
}

#[test]
fn issue_1374_falling_supply_stays_locked_out_across_feedback_at_the_tick() {
    let b = Bench::new();
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs\nmodule sar(input logic a, output logic q); assign q=a; endmodule",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{
        "a2d":[{"port":"a","node":"n","min_span_v":1.62}],"d2a":[{"port":"q","node":"q"}]}}}"#,
    );
    for end in [500, 490] {
        b.put(
            "dut.sp",
            &format!("UVLO\nVdd vdd 0 PWL(0 1.8 {end}p 0 5n 0)\nV1 n 0 1.7\nR1 q 0 1k\n.tran 10p 5n\n.end"),
        );
        let out = b.compare_recordings(
            &["dut.sv", "--digital-backend", "icarus"],
            &["--probe", "d(a)"],
            &["4", "8"],
        );
        let log = String::from_utf8(b.bytes("cosim.events")).unwrap();
        let levels: Vec<_> = log
            .lines()
            .filter_map(|line| line.split_once("\ta2d\ta\t").map(|(_, v)| v))
            .collect();
        assert_eq!(levels, ["1", "x"], "{log}");
        assert_eq!(super::boundary::scalar(&out, "d(a)"), 2.);
    }
}

#[test]
fn issue_2176_adaptive_pairs_fractional_and_exact_a2d_edges() {
    let b = Bench::new();
    b.put(
        "dut.sv",
        "`timescale 1ps/1ps\nmodule sar(input wire cmp); endmodule",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"settings":{"vdd":"vdd"},
        "ports":{"a2d":[{"port":"cmp","node":"ain"}]}}}"#,
    );
    for (duration, step, tick, expected) in [
        ("1u", "100n", "1ps", 2e-6 / 3.),
        ("1u", "10n", "100fs", 2e-6 / 3.),
        ("750n", "100n", "1ps", 500e-9),
    ] {
        b.put("dut.sp", &format!("triangle\nVin ain 0 PWL(0 0 {duration} 1 1.1u 1 2.1u 0)\nVdd vdd 0 1\nRin ain 0 1k\n.tran {step} 2.1u\n.end"));
        b.deterministic_recording(&["--tick", tick, "--vcd-out", "edges.vcd"]);
        let mut wave = b.wave("cosim.zwf");
        let time = column(&mut wave, "time_s");
        let cmp = column(&mut wave, "d(cmp)");
        let edges: Vec<_> = cmp
            .windows(2)
            .enumerate()
            .filter(|(_, v)| v[0] != v[1])
            .map(|(i, _)| i)
            .collect();
        assert_eq!(edges.len(), 2);
        let csv = success(b.run(&[
            "wave",
            "find",
            "cosim.zwf",
            "--probe",
            "d(cmp)",
            "--cross",
            "0.5",
        ]));
        let found: Vec<f64> = csv
            .lines()
            .skip(1)
            .map(|line| line.split(',').nth(1).unwrap().parse().unwrap())
            .collect();
        assert_eq!(found.len(), 2, "{csv}");
        for ((i, edge), want) in edges
            .into_iter()
            .zip(found)
            .zip([expected, 1.1e-6 + 2e-6 / 3.])
        {
            // Fractional events can lie between adjacent binary64 times.
            assert!(time[i + 1] - time[i] < 1e-20, "{csv}");
            assert!(time[i] <= edge && edge <= time[i + 1], "{csv}");
            assert!((edge - want).abs() < 1e-18, "{csv}");
        }
    }
}
