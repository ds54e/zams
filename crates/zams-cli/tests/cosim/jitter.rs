use super::{mc::mc, success, Bench};
use std::collections::BTreeMap;

fn values(out: &str) -> BTreeMap<&str, &str> {
    out.lines()
        .filter(|s| s.starts_with("jitter_"))
        .filter_map(|s| s.split_once(" = "))
        .collect()
}

fn rows(csv: &str) -> Vec<BTreeMap<&str, &str>> {
    let mut lines = csv.lines();
    let header = lines.next().unwrap();
    lines
        .map(|row| header.split(',').zip(row.split(',')).collect())
        .collect()
}

const SINE_MAP: &str = r#"{"schema_version":3,"structure":{"sample_ps":250,"ports":{"d2a":[{"port":"drive","node":"pad"}]}},"report":{"jitter":{"node":"diff","ref_node":"common","edge":"falling","threshold_v":0.13,"period_ps":100.908173562,"start_ps":60}}}"#;

fn sine() -> Bench {
    let b = Bench::new();
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs\nmodule dut(output reg drive=0); always #37 drive=~drive; endmodule",
    );
    b.put("dut.sp", "sub-tick clock\nVdd vdd 0 1\nRpad pad 0 1k\nVcm common 0 sin(0 0.4 2.4g)\nVbias bias common 0\nVclk clk bias sin(0 1 9.91g)\nRnoise diff clk 1k\n.tran 1p 4200p 0 2p\n.trannoise fmax=2g seed=54\n.end");
    b.put("map.json", SINE_MAP);
    b
}

#[test]
fn report_only_keeps_unresolved_jitter_without_masking_deck_measurements() {
    let b = sine();
    let run = || b.cosim_top("dut.sp", "dut", &["--no-wave", "--noise-scale", "0"]);
    let binding = super::expect_code(run(), 5);
    b.put(
        "map.json",
        &SINE_MAP.replace(r#""report":{"#, r#""report":{"report_only":true,"#),
    );
    let out = run();
    let err = String::from_utf8_lossy(&out.stderr);
    for metric in ["period", "c2c", "tie"] {
        assert!(
            err.contains(&format!(
                "jitter_{metric}_sigma_excess_s: INCONCLUSIVE (report only)"
            )),
            "{err}"
        );
    }
    let report = super::expect_code(out, 0);
    assert_eq!(values(&binding), values(&report));
    assert_eq!(
        values(&report)["jitter_period_sigma_excess_s"],
        "unresolved"
    );
    let csv = super::expect_code(mc(&b, "1", "1", &["--noise-scale", "0"]), 0);
    assert_eq!(rows(&csv)[0]["status"], "ok");

    let deck = std::fs::read_to_string(b.0.join("dut.sp")).unwrap();
    b.put(
        "dut.sp",
        &deck.replace(".end", ".meas tran missing when v(diff)=100\n.end"),
    );
    let out = run();
    assert!(String::from_utf8_lossy(&out.stderr)
        .lines()
        .any(|line| line == "missing: INCONCLUSIVE"));
    super::expect_code(out, 5);
}

#[test]
fn jitter_checkpoint_requires_the_same_measurement() {
    let b = sine();
    let map = SINE_MAP.replace("falling", "rising");
    b.put("map.json", &map);
    let run = |tag, opts: &[&str]| {
        b.recording_output(
            "dut.sp",
            "dut",
            tag,
            &[&["--noise-scale", "120"][..], opts].concat(),
        )
    };
    let cold = success(run("cold", &[]));
    success(run(
        "saved",
        &["--save-at", "1800ps", "--save-state", "a.ckp"],
    ));
    let restore = ["--restart", "a.ckp"];
    for (from, to) in [
        ("rising", "falling"),
        ("0.13", "0.14"),
        ("diff", "clk"),
        ("common", "bias"),
        ("100.908173562", "101"),
        (r#""start_ps":60"#, r#""start_ps":61"#),
        (r#""start_ps":60"#, r#""start_ps":60,"stop_ps":4100"#),
    ] {
        b.put("map.json", &map.replace(from, to));
        let out = run("changed", &restore);
        let err = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(3), "{from} -> {to}: {err}");
        assert!(err.contains("jitter") && err.contains("mismatch"), "{err}");
    }
    b.put("map.json", SINE_MAP);
    let scalar = b.cosim_top(
        "dut.sp",
        "dut",
        &["--noise-scale", "120", "--no-wave", "--restart", "a.ckp"],
    );
    assert_eq!(scalar.status.code(), Some(3), "{scalar:?}");
    assert!(String::from_utf8_lossy(&scalar.stderr).contains("jitter"));
    let structure = map.split_once(r#","report":"#).unwrap().0;
    b.put("map.json", &format!("{structure}}}"));
    let removed = run("removed", &restore);
    assert_eq!(removed.status.code(), Some(3), "{removed:?}");
    assert!(String::from_utf8_lossy(&removed.stderr).contains("jitter"));
    success(run(
        "plain",
        &["--save-at", "1800ps", "--save-state", "plain.ckp"],
    ));
    b.put("map.json", &map);
    let added = run("added", &["--restart", "plain.ckp"]);
    assert_eq!(added.status.code(), Some(3), "{added:?}");
    assert!(String::from_utf8_lossy(&added.stderr).contains("jitter"));
    let resumed = success(run("resumed", &restore));
    assert_eq!(values(&cold), values(&resumed));
    for suffix in ["events", "xwf2"] {
        assert!(b.bytes(&format!("cold.{suffix}")) == b.bytes(&format!("resumed.{suffix}")));
    }
}

#[test]
fn incremental_jitter_rechecks_the_measurement_before_reuse() {
    let b = sine();
    let run = |hit| {
        let out = b.cosim_top(
            "dut.sp",
            "dut",
            &[
                "--noise-scale",
                "120",
                "--no-wave",
                "--incremental",
                "--verify-cold",
            ],
        );
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(err.contains(&format!("cache_hit={hit}")), "{err}");
        assert!(err.contains("verify_cold_0_ulp=true"), "{err}");
        super::expect_code(out, 0)
    };
    let falling = run(false);
    b.put("map.json", &SINE_MAP.replace("falling", "rising"));
    let rising = run(false);
    let sigma = "jitter_period_sigma_s";
    assert_ne!(values(&falling)[sigma], values(&rising)[sigma]);
    assert_eq!(values(&rising), values(&run(true)));
}

#[test]
fn jitter_sine_floor_checkpoint_grids_ticks_and_mc() {
    let b = sine();
    let simulate = |gain, opts: &[&str]| {
        let flags = [&["--noise-scale", gain][..], opts].concat();
        super::expect_code(mc(&b, "2", "2", &flags), if gain == "0" { 5 } else { 0 })
    };
    let draw = ["--source", "Vbias", "--mean", "0", "--sigma", "0.2"];
    let noisy = simulate("120", &draw);
    let quiet = simulate("0", &draw);
    let paired = rows(&noisy);
    let floor = "jitter_period_sigma_floor_s";
    assert_ne!(paired[0][floor], paired[1][floor]);
    for (a, b) in paired.iter().zip(rows(&quiet)) {
        assert_eq!(a[floor], b["jitter_period_sigma_s"]);
    }

    let csv = simulate("120", &[]);
    assert!(!b.0.join("cosim.zwf").exists());
    let [first, second] = &rows(&csv)[..] else {
        panic!("expected two trials")
    };
    assert_eq!(first["status"], "ok");
    assert_eq!(second["status"], "ok");
    assert_ne!(
        first["jitter_period_sigma_s"],
        second["jitter_period_sigma_s"]
    );
    let run = |tag, opts: &[&str]| {
        let wave = format!("{tag}.zwf");
        let events = format!("{tag}.events");
        let flags = [&["--wave-out", &wave, "--event-log", &events][..], opts].concat();
        success(b.cosim_top("dut.sp", "dut", &flags))
    };
    let cold = run(
        "cold",
        &[
            "--noise-scale",
            "120",
            "--save-at",
            "1800ps",
            "--save-state",
            "cut",
        ],
    );
    assert!(
        cold.lines()
            .find_map(|s| s.strip_prefix("rollback_count="))
            .unwrap()
            .parse::<usize>()
            .unwrap()
            > 0
    );
    let restored = run("restored", &["--noise-scale", "120", "--restart", "cut"]);
    assert_eq!(values(&cold), values(&restored));
    let measured = values(&cold);
    assert_eq!(measured["jitter_floor_edges"].parse::<f64>().unwrap(), 41.);
    for (name, value) in &measured {
        assert_eq!(
            value.parse::<f64>().unwrap(),
            first[*name].parse::<f64>().unwrap()
        );
    }
    for (n, tick, grid, mode) in [
        ("a", "1ps", "uniform", "event"),
        ("b", "100fs", "adaptive", "event"),
        ("c", "10fs", "uniform", "event"),
        ("d", "1ps", "uniform", "sampled"),
    ] {
        let out = run(
            n,
            &[
                "--tick",
                tick,
                "--wave-grid",
                grid,
                "--noise-scale",
                "0",
                "--mode",
                mode,
            ],
        );
        let quiet = values(&out);
        for m in ["period", "c2c", "tie"] {
            let f = format!("jitter_{m}_sigma_floor_s");
            let floor = quiet[f.as_str()].parse::<f64>().unwrap();
            println!("{tick} {m} floor {floor:e} s");
            assert!(floor < 10e-15, "{tick} {m} {floor:e}");
            if tick == "1ps" && mode == "event" {
                assert_eq!(quiet[&*f], measured[&*f]);
            }
            assert_eq!(quiet[&*format!("jitter_{m}_sigma_excess_s")], "unresolved");
            assert_eq!(
                quiet[&*format!("jitter_{m}_unresolved")]
                    .parse::<f64>()
                    .unwrap(),
                1.
            );
        }
    }
}

#[test]
fn jitter_short_aperture_is_unresolved_in_mc() {
    let b = Bench::new();
    b.put("dut.sv", "module dut; endmodule");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{},"report":{"jitter":{"node":"clk","period_ps":100}}}"#,
    );
    b.put("dut.sp", "quiet input\nVclk clk 0 1\n.tran 1p 10p\n.end");
    let mc = super::expect_code(mc(&b, "1", "1", &[]), 5);
    assert!(mc.lines().nth(1).unwrap().starts_with("0,unresolved,0,0,"));
}

#[test]
#[ignore = "requires third_party/osdi with SG13G2 PSP103, ngspice-47 and Xezim"]
fn jitter_psp103_cp_pll_ngspice47() {
    let b = Bench::new();
    let fixtures = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/cosim/psp103");
    let bundle =
        zams_api::clean_canonicalize(&zams_cli::env_compat::osdi_dir(None).unwrap()).unwrap();
    let output = std::process::Command::new(if cfg!(windows) { "python" } else { "python3" })
        .args(["-B", "-E", "-s"])
        .current_dir(&b.0)
        .arg(fixtures.join("pll_jitter.py"))
        .arg(env!("CARGO_BIN_EXE_zams"))
        .arg(bundle)
        .arg(super::xezim::binary().expect("this comparison requires Xezim"))
        .output()
        .unwrap();
    print!("{}", success(output));
}

#[test]
fn noiseless_floor_preserves_noise_cell_breakpoints() {
    let b = Bench::new();
    b.put("dut.sv", "module dut; endmodule");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"sample_ps":250},"report":{"jitter":{"node":"clk","threshold_v":0.13,"period_ps":100.908173562}}}"#,
    );
    b.put(
        "dut.sp",
        "Ideal clock without device noise\nVclk clk 0 sin(0 1 9.91g)\n.tran 2p 1200p 0 10p\n.end",
    );
    let run = |name, gain| {
        b.recording(
            "dut.sp",
            "dut",
            name,
            &[
                "--wave-grid",
                "adaptive",
                "--noise-fmax",
                "1t",
                "--noise-scale",
                gain,
            ],
        )
    };
    let clocked = run("clocked", "1");
    let quiet = run("quiet", "0");
    let (measured, floor) = (values(&clocked), values(&quiet));
    assert_eq!(measured["jitter_edges"], floor["jitter_edges"]);
    for metric in ["period", "c2c", "tie"] {
        let sigma = format!("jitter_{metric}_sigma_s");
        let matched = format!("jitter_{metric}_sigma_floor_s");
        assert_eq!(measured[matched.as_str()], floor[sigma.as_str()]);
        assert_eq!(
            measured[format!("jitter_{metric}_sigma_excess_s").as_str()],
            "unresolved"
        );
    }
    // The 0.5 ps noise grid is finer than the solver maximum and SV tick.
    let times = super::column(&mut b.wave("quiet.zwf"), "time_s");
    assert_eq!(times, super::column(&mut b.wave("clocked.zwf"), "time_s"));
    for k in 1..2400 {
        let edge = k as f64 * 0.5e-12;
        let i = times.partition_point(|t| *t < edge - 1e-23);
        assert!((times[i] - edge).abs() < 1e-23, "{edge:e}");
    }
}
