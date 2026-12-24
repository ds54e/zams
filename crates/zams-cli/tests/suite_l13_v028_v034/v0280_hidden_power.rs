#[path = "../support/char28.rs"]
mod support;
use std::{fs, process::Command};
use support::Case;

#[test]
fn conditional_group_counts() {
    let (lib,json)=Case::new().run("cells=[\"INV\",\"BUF\",\"XOR2\",\"NAND2\",\"NOR2\",\"AOI21\",\"OAI21\",\"MUX2\",\"PAD\",\"LATCH\",\"DFF\"]\nslews_ps=[20]\nloads_ff=[10]\nsettle_ps=320",&["--threads","12"]);
    for (name, n) in [
        ("INV", 0),
        ("BUF", 0),
        ("XOR2", 0),
        ("NAND2", 2),
        ("NOR2", 2),
        ("AOI21", 7),
        ("OAI21", 7),
        ("MUX2", 6),
        ("PAD", 1),
        ("LATCH", 4),
        ("DFF", 8),
    ] {
        let cell = lib
            .split_once(&format!("cell ({name})"))
            .unwrap()
            .1
            .split("  cell (")
            .next()
            .unwrap();
        assert_eq!(
            cell.matches("internal_power () { when").count(),
            n,
            "{name}"
        );
        assert_eq!(cell.matches("rise_power (passive)").count(), n);
        assert_eq!(cell.matches("fall_power (passive)").count(), n);
    }
    assert!(json.contains("not_characterized"));
}

#[test]
fn ngspice_signed_rail_only() {
    match Command::new("ngspice").arg("--version").output() {
        Ok(_) => {}
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            assert_ne!(
                std::env::var("ZAMS_REQUIRE_NGSPICE").as_deref(),
                Ok("1"),
                "ZAMS_REQUIRE_NGSPICE=1 but ngspice not found"
            );
            return;
        }
        Err(e) => panic!("failed to probe ngspice: {e}"),
    }
    let dir = Case::new();
    let body = "* NAND
.model n nmos level=1 vto=0.32 kp=200u
.model p pmos level=1 vto=-0.32 kp=200u
m1 y a mid 0 n w=2u l=0.1u
m2 mid b 0 0 n w=2u l=0.1u
m3 y a vdd vdd p w=1u l=0.1u
m4 y b vdd vdd p w=1u l=0.1u
ra a 0 1meg
ca a vdd 10f
cb b vdd 10f
rb vdd 0 100k
";
    fs::write(dir.0.join("nand.sp"), format!("{body}.end\n")).unwrap();
    let spec = "cell=\"NAND2\"\nnetlist=\"nand.sp\"\nslews_ps=[30]\nloads_ff=[10]\nsettle_ps=500";
    let (lib, _) = dir.run(spec, &[]);
    let group = lib.split_once("when : \"!b\";").unwrap().1;
    let mut sum = 0.;
    let mut expected = 0.;
    for (edge, a, b) in [("rise", 0, 1), ("fall", 1, 0)] {
        let value = group
            .split_once(&format!("{edge}_power (passive) {{ values (\""))
            .unwrap()
            .1
            .split('"')
            .next()
            .unwrap()
            .parse::<f64>()
            .unwrap()
            * 1e-12;
        let mut prev = None;
        for step in [0.2, 0.1] {
            let deck = format!(
                "{body}vrail vdd 0 1
vb b 0 0
va a 0 pwl(25p {a} 75p {b})
cl y 0 10f
.control
op
print i(vrail)
alter va dc={b}
op
print i(vrail)
reset
tran {step}p 575p 0 {step}p
meas tran charge integ i(vrail) from=0 to=575p
quit
.endc
.end\n"
            );
            fs::write(dir.0.join("oracle.sp"), deck).unwrap();
            let o = Command::new("ngspice")
                .current_dir(&dir.0)
                .args(["-n", "-b", "oracle.sp"])
                .output()
                .unwrap();
            let log = String::from_utf8(o.stdout).unwrap();
            let read = |key: &str| {
                log.lines()
                    .filter_map(|l| l.split_once('='))
                    .filter(|(k, _)| k.trim() == key)
                    .map(|(_, v)| v.split_whitespace().next().unwrap().parse::<f64>().unwrap())
                    .collect::<Vec<_>>()
            };
            let dc = read("i(vrail)");
            let e = -read("charge")[0] + dc[0] * 50e-12 + dc[1] * 525e-12;
            if let Some(old) = prev {
                assert!(f64::abs(old - e) < 0.005 * e.abs());
            }
            prev = Some(e);
            assert!((value - e).abs() < 0.03 * e.abs(), "{value} {e} {log}");
        }
        sum += value;
        expected += prev.unwrap();
    }
    assert!(
        (sum - expected).abs() < 0.03 * expected.abs().max(1e-16),
        "{sum} {expected}"
    );
}

#[test]
fn signed_tables_and_raw_intervals_are_bit_stable() {
    let dir = Case::new();
    let mut reference = None;
    for n in ["1", "4", "12", "20"] {
        for cold in [false, true] {
            let mut args = vec!["--threads", n];
            if cold {
                args.push("--cold");
            }
            let axes = if cold {
                "slews_ps=[24,20]\nloads_ff=[11,9]"
            } else {
                "slews_ps=[20,24]\nloads_ff=[9,11]"
            };
            let (lib, json) = dir.run(&format!("cell=\"NAND2\"\nsettle_ps=320\n{axes}"), &args);
            let bits = json
                .split_once("\"hidden\":[")
                .unwrap()
                .1
                .split([',', ':', '[', ']', '}'])
                .filter_map(|s| s.trim().parse::<f64>().ok())
                .map(f64::to_bits)
                .collect::<Vec<_>>();
            assert!(bits.len() > 1000);
            let actual = (lib, bits);
            if let Some(expected) = &reference {
                assert!(&actual == expected, "{n} threads cold={cold}");
            } else {
                reference = Some(actual);
            }
        }
    }
}
