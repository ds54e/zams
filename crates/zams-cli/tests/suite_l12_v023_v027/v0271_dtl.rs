#[path = "../cosim/retired.rs"]
mod retired;
#[path = "../support/v0270.rs"]
mod support;
use support::Bench;

fn fixture() -> Bench {
    let b = Bench::new();
    b.put("dut.sp", include_str!("../cosim/sar.cir"));
    b.put(
        "map.json",
        include_str!("../cosim/map.json")
            .replace(
                "\"ports\": {",
                r#""ports": {"host":[{"port":"sel","width":2,"init":"00"}],"#,
            )
            .replace(
                "\"port\": \"trial\"",
                "\"port\": \"trial\", \"tr_ps\":0, \"rhi\":50, \"rlo\":50",
            ),
    );
    b.put(
        "dut.sv",
        include_str!("../cosim/sar.sv")
            .replace("module sar(", "module sar(input wire [1:0] sel, ")
            .replace("#10 trial[0] = cmp;", "#10 trial[0] = sel[0] ? 1'b0 : cmp;"),
    );
    b.put("steps", "#zams.dtl/1 tick_fs=1000\n21 sel 01\n48 sel 10\n");
    b
}

fn parity(b: &Bench, extra: &[&str]) {
    let run = |name: &str, args: &[&str]| b.ok(name, &[extra, args].concat());
    let saved = run("parent", &["--save-at", "19ps", "--save-state", "image"]);
    assert!(saved.contains("branch.t_actual=20"), "{saved}");
    let cold = run("cold", &["--branch-stim", "steps"]);
    let branch = run("branch", &["--restart", "image", "--branch-stim", "steps"]);
    for ext in ["events", "fst", "zwf"] {
        assert!(
            b.bytes(&format!("cold.{ext}")) == b.bytes(&format!("branch.{ext}")),
            "{ext}"
        );
    }
    assert_ne!(b.bytes("parent.events"), b.bytes("branch.events"));
    for key in [
        "ipc_exchanges=",
        "rollback_count=",
        "wasted_steps=",
        "committed_trajectory_hash=",
        "event_log_hash=",
        "effective_edges=",
    ] {
        let expected = cold.lines().find(|line| line.starts_with(key)).unwrap();
        assert!(
            branch.lines().any(|line| line == expected),
            "{branch} missing {expected}"
        );
    }
}
#[test]
fn actual_cut_stop_and_workers() {
    let b = fixture();
    let mut baseline = None;
    for n in ["1", "4", "12", "20"] {
        parity(&b, &["--threads", n]);
        std::fs::remove_file(b.0.join("image")).unwrap();
        let wave = b.bytes("branch.zwf");
        assert_eq!(&wave, baseline.get_or_insert(wave.clone()));
    }
}
#[test]
fn invalid_edges_and_plain_restore() {
    let b = fixture();
    b.ok("saved", &["--save-at", "19ps", "--save-state", "image"]);
    let strict = ["--restart", "image", "--branch-stim", "steps"];
    for line in [
        "20 sel 11",
        "49 sel 11",
        "21 cmp 1",
        "21 trial 111",
        "22 sel 00\n21 sel 01",
        "21 sel 0",
        "21 sel 00\n21 sel 11",
    ] {
        b.put("steps", format!("#zams.dtl/1 tick_fs=1000\n{line}\n"));
        assert_eq!(b.run("bad", &strict).status.code(), Some(3), "{line}");
    }
    for text in ["", "#zams.stim/1 tick_fs=1000", "#zams.dtl/1 tick_fs=10"] {
        b.put("steps", text);
        assert_eq!(b.run("bad", &strict).status.code(), Some(3));
    }
    b.put("steps", "#zams.dtl/1 tick_fs=1000\n");
    b.ok("empty", &strict);
    for ext in ["events", "fst", "zwf"] {
        assert!(b.bytes(&format!("empty.{ext}")) == b.bytes(&format!("saved.{ext}")));
    }
    let src = String::from_utf8(b.bytes("dut.sv")).unwrap();
    b.put("dut.sv", src.replace("sel[0] ?", "!sel[0] ?"));
    assert_eq!(b.run("bad", &strict).status.code(), Some(3));
    let stale = b.run("bad", &["--restart", "image"]);
    assert_eq!(stale.status.code(), Some(3));
    assert!(String::from_utf8_lossy(&stale.stderr).contains("project_sha256"));
    b.put("dut.sv", src);
    b.ok("plain", &["--restart", "image"]);
    assert_eq!(
        b.run(
            "bad",
            &[
                "--save-at",
                "0ps",
                "--save-state",
                "new",
                "--branch-stim",
                "steps"
            ]
        )
        .status
        .code(),
        Some(2)
    );
}
#[test]
fn four_state_noop_and_sample_grid() {
    let b = fixture();
    b.put("steps", "#zams.dtl/1 tick_fs=1000\n21 sel 00\n");
    let original = b.ok("original", &[]);
    let r = b.ok("noop", &["--branch-stim", "steps"]);
    assert!(r.contains("effective_edges=0"));
    let hash = original
        .lines()
        .find(|l| l.starts_with("committed_trajectory_hash="))
        .unwrap();
    assert!(r.contains(hash));
    assert_ne!(b.bytes("original.zwf"), b.bytes("noop.zwf"));
    b.put("steps", "#zams.dtl/1 tick_fs=1000\n21 sel xz\n");
    assert!(b
        .ok("xz", &["--branch-stim", "steps"])
        .contains("effective_edges=1"));
    retired::check(&b.run(
        "bad",
        &["--digital-backend", "verilator", "--branch-stim", "steps"],
    ));
    let map = String::from_utf8(b.bytes("map.json")).unwrap();
    b.put(
        "map.json",
        map.replace("\"ports\":", "\"sample_ps\": 2, \"ports\":"),
    );
    assert_eq!(
        b.run("bad", &["--mode", "sampled", "--branch-stim", "steps"])
            .status
            .code(),
        Some(3)
    );
}
#[test]
fn verilator_binary_replay() {
    let b = fixture();
    b.ok("saved", &["--save-at", "19ps", "--save-state", "seed"]);
    // A replay must not reach the image with another simulator.
    retired::check(&b.run(
        "replay",
        &["--digital-backend", "verilator", "--restart", "seed"],
    ));
    assert!(!b.0.join("replay.zwf").exists());
    parity(&b, &["--digital-backend", "icarus"]);
}

#[test]
fn sar_branch_agrees_with_ngspice_47() {
    let Some(ngspice) = crate::oracle::ngspice() else {
        return;
    };
    let b = fixture();
    b.put("steps", "#zams.dtl/1 tick_fs=1000\n21 sel 01\n");
    b.ok("saved", &["--save-at", "19ps", "--save-state", "image"]);
    let report = b.ok("branch", &["--restart", "image", "--branch-stim", "steps"]);
    let events = String::from_utf8(b.bytes("branch.events")).unwrap();
    let mut deck = include_str!("../cosim/sar.cir")
        .split(".tran")
        .next()
        .unwrap()
        .to_string();
    for bit in 0..3 {
        let mut points = String::new();
        let mut last = "0";
        for line in events.lines() {
            let f = line.split_whitespace().collect::<Vec<_>>();
            if f[1] != "d2a" || f[2] != format!("trial[{bit}]") {
                continue;
            }
            let tick = f[0].split_once('.').unwrap().0.parse::<u64>().unwrap();
            if tick > 0 {
                points.push_str(&format!(" {}p {last}", tick as f64 - 0.0001));
            }
            last = f[3];
            points.push_str(&format!(" {tick}p {last}"));
        }
        deck.push_str(&format!(
            "Vd{bit} d{bit} 0 PWL({points})\nRd{bit} d{bit} b{bit} 50\n"
        ));
    }
    deck.push_str(".options reltol=1e-8\n.tran 0.01p 48p\n.meas tran falling when v(cmp)=0.48 fall=1\n.meas tran rising when v(cmp)=0.52 rise=1\n.meas tran msb find v(cmp) at=20p\n.meas tran mid find v(cmp) at=30p\n.end\n");
    b.put("oracle.sp", deck);
    let output = std::process::Command::new(&ngspice)
        .current_dir(&b.0)
        .args(["-b", "oracle.sp"])
        .output()
        .unwrap();
    let text = String::from_utf8(output.stdout).unwrap();
    assert!(output.status.success(), "{text}");
    let measure = |name: &str| {
        text.lines()
            .find(|line| line.starts_with(name))
            .unwrap_or_else(|| panic!("{text}"))
            .split_whitespace()
            .nth(2)
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    let code = 4 * usize::from(measure("msb") > 0.52) + 2 * usize::from(measure("mid") > 0.52);
    assert!(report.contains(&format!("SAR code {code:03b}")), "{report}");
    for (name, value) in [("falling", "0"), ("rising", "1")] {
        let line = events
            .lines()
            .find(|line| !line.starts_with("0.") && line.ends_with(&format!("\ta2d\tcmp\t{value}")))
            .unwrap();
        let (whole, frac) = line
            .split_whitespace()
            .next()
            .unwrap()
            .split_once('.')
            .unwrap();
        let actual = whole.parse::<f64>().unwrap()
            + u64::from_str_radix(frac, 16).unwrap() as f64 / 2f64.powi(64);
        let expected = measure(name) * 1e12;
        eprintln!("{name}: {actual:.8} ps, ngspice {expected:.8} ps");
        assert!((actual - expected).abs() <= 0.05);
    }
}

#[test]
fn sampled_and_crossing_ticks() {
    for mode in ["sampled", "event"] {
        let b = fixture();
        b.put("steps", "#zams.dtl/1 tick_fs=1000\n24 sel 01\n33 sel 10\n");
        b.ok(
            "saved",
            &["--mode", mode, "--save-at", "19ps", "--save-state", "image"],
        );
        b.ok("cold", &["--mode", mode, "--branch-stim", "steps"]);
        b.ok(
            "branch",
            &[
                "--mode",
                mode,
                "--restart",
                "image",
                "--branch-stim",
                "steps",
            ],
        );
        for ext in ["events", "fst", "zwf"] {
            assert!(b.bytes(&format!("cold.{ext}")) == b.bytes(&format!("branch.{ext}")));
        }
    }
}

#[test]
#[cfg(unix)]
fn vpi_senses_include_the_host_bus() {
    let b = fixture();
    let run = |wave: &str, args: &[&str]| {
        let o = std::process::Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&b.0)
            .args([
                "cosim",
                "dut.sp",
                "dut.sv",
                "--top",
                "sar",
                "--connect",
                "map.json",
                "--sync",
                "vpi",
                "--digital-backend",
                "icarus",
                "--wave-out",
                wave,
            ])
            .args(args)
            .output()
            .unwrap();
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    };
    run(
        "parent.zwf",
        &["--save-at", "19ps", "--save-state", "image"],
    );
    run("cold.zwf", &["--branch-stim", "steps"]);
    run(
        "branch.zwf",
        &["--restart", "image", "--branch-stim", "steps"],
    );
    assert!(b.bytes("cold.zwf") == b.bytes("branch.zwf"));
    assert_ne!(b.bytes("parent.zwf"), b.bytes("branch.zwf"));
}

#[test]
fn three_islands_follow_one_host_bus() {
    let b = Bench::new();
    for id in ["a", "b", "c"] {
        b.put(
            &format!("{id}.sp"),
            "island\nVdd vdd 0 1\nR1 pad out 1k\nC1 out 0 10f\n.tran 1p 48p\n.end\n",
        );
    }
    b.put("dut.sv","`timescale 1ps/1ps\nmodule sar(input wire [2:0] sel,output wire a,b,c,input x,y,z); assign {a,b,c}=sel; endmodule");
    b.put("map.json",r#"{"schema_version":3,"structure":{"islands":{"aa":"a.sp","bb":"b.sp","cc":"c.sp"},"ports":{"host":[{"port":"sel","width":3,"init":"000"}],"d2a":[{"port":"a","node":"aa.pad"},{"port":"b","node":"bb.pad"},{"port":"c","node":"cc.pad"}],"a2d":[{"port":"x","node":"aa.out"},{"port":"y","node":"bb.out"},{"port":"z","node":"cc.out"}]}}}"#);
    b.put(
        "steps",
        "#zams.dtl/1 tick_fs=1000\n1 sel 101\n15 sel 111\n30 sel 010\n",
    );
    b.ok("cold", &["--branch-stim", "steps", "--threads", "1"]);
    for n in ["1", "4", "12", "20"] {
        let image = format!("image{n}");
        b.ok(
            "saved",
            &["--threads", n, "--save-at", "0ps", "--save-state", &image],
        );
        b.ok(
            "branch",
            &[
                "--threads",
                n,
                "--restart",
                &image,
                "--branch-stim",
                "steps",
            ],
        );
        for ext in ["events", "fst", "zwf"] {
            assert!(
                b.bytes(&format!("cold.{ext}")) == b.bytes(&format!("branch.{ext}")),
                "{n} {ext}"
            );
        }
    }
}
