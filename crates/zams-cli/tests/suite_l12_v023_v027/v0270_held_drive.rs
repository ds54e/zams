#[path = "../support/v0270.rs"]
mod support;
use support::Bench;
fn crossing(bytes: Vec<u8>, name: &str, level: &str) -> f64 {
    let text = String::from_utf8(bytes).unwrap();
    let line = text
        .lines()
        .find(|line| line.ends_with(&format!("\ta2d\t{name}\t{level}")))
        .unwrap_or_else(|| panic!("{text}"));
    let (a, b) = line
        .split_whitespace()
        .next()
        .unwrap()
        .split_once('.')
        .unwrap();
    a.parse::<f64>().unwrap() + u64::from_str_radix(b, 16).unwrap() as f64 / 2f64.powi(64)
}
#[test]
fn rc_holds_at_the_actual_exchange() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "rc\nVdd vdd 0 1\nC1 out 0 100f\n.tran 1p 160p\n.end\n",
    );
    b.put("dut.sv","`timescale 1ps/1ps\nmodule sar(output reg d,input q);initial begin d=0;#10 d=1;#20 d=0;end endmodule");
    b.put("map.json",r#"{"schema_version":3,"structure":{"settings":{"high_ratio":0.5,"low_ratio":0.25},"ports":{"d2a":[{"port":"d","node":"out","rhi":1000,"rlo":1000,"tr_ps":0}],"a2d":[{"port":"q","node":"out"}]}}}"#);
    assert_eq!(b.run("bad", &["--held-drive"]).status.code(), Some(2));
    b.ok(
        "saved",
        &["--save-at", "9", "image", "--wave-grid", "uniform"],
    );
    let report = b.ok(
        "held",
        &[
            "--restore",
            "image",
            "--held-drive",
            "--wave-grid",
            "uniform",
        ],
    );
    let samples = |name: &str| {
        let mut reader =
            zams_cli::xwf2::Reader::open(std::fs::File::open(b.0.join(name)).unwrap()).unwrap();
        let col = reader.labels().iter().position(|v| v == "v(out)").unwrap();
        reader
            .samples(col, 0..30)
            .unwrap()
            .into_iter()
            .map(f64::to_bits)
            .collect::<Vec<_>>()
    };
    assert_eq!(samples("saved.xwf2"), samples("held.xwf2"));
    assert!(report.contains("branch.t_actual=10"), "{report}");
    let t = crossing(b.bytes("held.events"), "q", "1");
    eprintln!(
        "RC crossing {t:.9} ps, error {:.9} ps",
        (t - 10. - 100. * 2f64.ln()).abs()
    );
    assert!((t - 10. - 100. * 2f64.ln()).abs() <= 0.01, "{t} ps");
    assert!(!String::from_utf8(b.bytes("held.events"))
        .unwrap()
        .contains("30.0000000000000000\td2a"));
}

#[test]
fn sar_logged_drives_replay_in_ngspice_47() {
    use std::process::Command;
    let b = Bench::new();
    let deck = include_str!("../cosim/sar.cir");
    b.put("dut.sp", deck);
    b.put("dut.sv", include_str!("../cosim/sar.sv"));
    b.put(
        "map.json",
        include_str!("../cosim/map.json").replace(
            "\"port\": \"trial\"",
            "\"port\": \"trial\", \"tr_ps\":0, \"rhi\":50, \"rlo\":50",
        ),
    );
    b.ok("saved", &["--save-at", "19", "image"]);
    b.ok("held", &["--restore", "image", "--held-drive"]);
    let events = String::from_utf8(b.bytes("held.events")).unwrap();
    let mut oracle = deck.split(".tran").next().unwrap().to_string();
    for bit in 0..3 {
        let mut points = String::new();
        let mut last = "0";
        for line in events.lines() {
            let f = line.split_whitespace().collect::<Vec<_>>();
            if f[1] != "d2a" || f[2] != format!("trial[{bit}]") {
                continue;
            }
            let tick = f[0].split_once('.').unwrap().0.parse::<u64>().unwrap();
            assert!(tick <= 20);
            if tick != 0 {
                points.push_str(&format!(" {}p {last}", tick as f64 - 0.0001));
            }
            last = f[3];
            points.push_str(&format!(" {tick}p {last}"));
        }
        oracle.push_str(&format!(
            "Vd{bit} d{bit} 0 PWL({points})\nRd{bit} d{bit} b{bit} 50\n"
        ));
    }
    oracle.push_str(
        ".options reltol=1e-8\n.tran 0.01p 48p\n.meas tran edge when v(cmp)=0.48 fall=1\n.end\n",
    );
    b.put("oracle.sp", oracle);
    let output = match Command::new("ngspice")
        .current_dir(&b.0)
        .args(["-b", "oracle.sp"])
        .output()
    {
        Ok(out) => out,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            assert_ne!(
                std::env::var("ZAMS_REQUIRE_NGSPICE").as_deref(),
                Ok("1"),
                "ZAMS_REQUIRE_NGSPICE=1 but ngspice not found"
            );
            return;
        }
        Err(e) => panic!("failed to spawn ngspice: {e}"),
    };
    let text = String::from_utf8(output.stdout).unwrap();
    assert!(output.status.success(), "{text}");
    let expected = text
        .lines()
        .find(|s| s.starts_with("edge"))
        .unwrap()
        .split_whitespace()
        .nth(2)
        .unwrap()
        .parse::<f64>()
        .unwrap()
        * 1e12;
    let measured = crossing(events.into_bytes(), "cmp", "0");
    eprintln!(
        "SAR crossing {measured:.9} ps, ngspice {expected:.9} ps, error {:.9} ps",
        (expected - measured).abs()
    );
    assert!(
        (expected - measured).abs() <= 0.05,
        "{expected} vs {measured} ps"
    );
}

#[test]
fn real_drive_is_frozen_without_suffix_hdl() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "real drive\nR1 out 0 1k\nC1 out 0 10f\n.tran 1p 60p\n.end\n",
    );
    b.put("dut.sv","`timescale 1ps/1ps\nmodule sar(output reg [63:0] d);initial begin d=$realtobits(0.0);#10 d=$realtobits(1.0);#10 d=$realtobits(0.0);end endmodule");
    b.put("map.json",r#"{"schema_version":3,"structure":{"ports":{"d2a_real":[{"port":"d","node":"out","r_ohm":1000}]}}}"#);
    b.ok("parent", &["--save-at", "10", "image"]);
    b.ok("held", &["--restore", "image", "--held-drive"]);
    let events = String::from_utf8(b.bytes("held.events")).unwrap();
    assert_eq!(events.lines().filter(|s| s.contains("d2a_real")).count(), 2);
    let mut wave =
        zams_cli::xwf2::Reader::open(std::fs::File::open(b.0.join("held.xwf2")).unwrap()).unwrap();
    let idx = wave.labels().iter().position(|s| s == "v(out)").unwrap();
    let v = wave.samples(idx, 0..wave.rows()).unwrap();
    assert!((v.last().unwrap() - 0.5).abs() < 0.001);
}
